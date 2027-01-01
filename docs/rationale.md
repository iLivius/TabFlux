# Rationale

**What this page covers.** Why TabFlux is built the way it is. Each section states a
decision, the problem it answers and the page that describes how it works; Table 1 lists
the decisions together.

**The problem.** A classifier of microbial profiles is easy to overrate. Samples from one
study share a protocol, a sequencing depth and a sampling design
([Sinha et al. 2017](https://doi.org/10.1038/nbt.3981)), so under random cross-validation
a model can score well by recognising the study rather than the biology
([Wirbel et al. 2021](https://doi.org/10.1186/s13059-021-02306-1);
[Roberts et al. 2017](https://doi.org/10.1111/ecog.02881)), and taxa or settings chosen on
all samples have already seen the test samples
([Ambroise and McLachlan 2002](https://doi.org/10.1073/pnas.102102699);
[Varma and Simon 2006](https://doi.org/10.1186/1471-2105-7-91); background:
[Introduction](introduction.md)). A score is also worth reporting only if it can be
produced again, from a run that combines R and Python and draws random numbers at many
points.

**How TabFlux handles it.** Once a grouping column is named, every split keeps whole
groups together, and by default feature selection and tuning are repeated inside every
outer fold ([the honest estimate](#the-honest-estimate-is-the-default)). Depth is
normalised [sample by sample](#per-sample-depth-normalisation), every learner is scored
on the same folds under [one decision rule](#tabpfn-and-a-random-forest-one-decision-rule),
and [a failed fit stops the run](#a-failure-stops-the-run). The run is made of
[step files](#plain-r-steps-one-configuration-file) in a
[container image](#container-and-seeds) with fixed package versions, and each stage has
its own seed.

**Table 1.** Each design decision, the problem it answers, the setting that controls it
(its value in the template `config.yaml`; "fixed": no setting changes it) and the page
that describes it.

| Decision | Problem it answers | Setting (template value) | Described in |
|---|---|---|---|
| Whole groups on one side of every split | a model scored on groups it trained on can recognise the group | `dataset.group` (`study`) | [Grouping and fold size](workflow/grouping.md) |
| Selection and tuning inside every outer fold | taxa and settings chosen on all samples have seen the test samples | `evaluation.nested` (`true`) | [3. Nested, or not](workflow/evaluation.md#3-nested-or-not) |
| A fold design that fits the groups | a fold made of one single-class group scores one class only | `evaluation.outer` (`lodo`) | [When it does not work](workflow/grouping.md#when-it-does-not-work-and-what-to-do-instead) |
| Depth normalised per sample | read depth differs between samples and groups | `preprocessing.normalization` (`tss_log`), `preprocessing.pseudocount` (`1e-6`) | [Depth normalisation](workflow/data-preparation.md#depth-normalisation) |
| One decision rule for every learner | learners picking classes by different rules are not compared fairly | `evaluation.prior_correction` (`true`) | [Which category is predicted](workflow/evaluation.md#which-category-is-predicted) |
| Balanced accuracy as the headline score | plain accuracy rewards naming the largest class | fixed | [What gets reported](workflow/evaluation.md#what-gets-reported) |
| A failed fit stops the run | a stand-in's scores reported under a learner's name | `preprocessing.learner_fallback` (`false`) | [When a fit or a prediction fails](workflow/learners.md#when-a-fit-or-a-prediction-fails) |
| Step files with saved output | a failed run must say where it stopped; a report should be rebuilt without computing | fixed | [Code structure](workflow/structure.md), [Run it step by step](getting-started/interactive.md) |
| An own seed per stage and learner | one learner's results changing when another is added | `execution.seed` (`42`) | [Random numbers](workflow/learners.md#random-numbers) |
| One container image | a rebuild that installs other package versions | fixed (image `ghcr.io/ilivius/tabflux:1.7.0`) | [Installation](getting-started/installation.md) |

## The honest estimate is the default

With a grouping column in `dataset.group`, as in every shipped configuration, every split
keeps whole groups, whatever `evaluation.outer` asks for; without one, the folds are
random and stratified by class ([Evaluation design](workflow/evaluation.md), whose
Figure 1 shows the nested, grouped design).

Grouped is not the same as leave-one-dataset-out. Both cFMD configurations group by
dataset and split by k-fold cross-validation over those groups, because most cFMD
datasets hold a single food category. A leave-one-dataset-out fold made of one such
dataset tests one class only: its balanced accuracy reduces to the share of that class's
samples predicted correctly, and AUC (the area under the ROC curve) is undefined
([When it does not work](workflow/grouping.md#when-it-does-not-work-and-what-to-do-instead)).
Leave-one-dataset-out is the right choice when the groups are internally mixed, as the
amplicon demo's nine fields are, and one option among several otherwise
([Choosing between them](workflow/evaluation.md#choosing-between-them) lists the shipped
designs).

Nesting is what costs: selection and tuning run once per outer fold instead of once per
run ([3. Nested, or not](workflow/evaluation.md#3-nested-or-not)). The inner loop inside
each fold only ranks candidate settings, keeps whole groups as well, and its scores are
never part of the estimate ([4. The inner loop](workflow/evaluation.md#4-the-inner-loop)).

## Per-sample depth normalisation

Read depth differs between samples and groups (Table 1 of the
[Introduction](introduction.md#from-a-microbial-community-to-a-feature-table)), and the
total of a sequencing run says nothing about the community
([Gloor et al. 2017](https://doi.org/10.3389/fmicb.2017.02224)). Every option of
`preprocessing.normalization` works on each sample alone: the default, `tss_log`, divides
each count by that sample's total and takes a log
([Depth normalisation](workflow/data-preparation.md#depth-normalisation)). An external
sample is therefore normalised exactly as a training sample, and no test sample can shape
the training data through this step.

The steps that do learn from the data are refitted on the training part of every fold.
In each learner's graph: robustify (fills missing values, encodes factors, drops constant
columns) and z-score scaling (each taxon to mean 0 and standard deviation 1), both left
out only with `preprocessing.filtering: false` and selection off; the optional taxon
filter; class balancing when it is on
([The graph every learner sits behind](workflow/learners.md#the-graph-every-learner-sits-behind)).
Outside the graph: feature selection, when the evaluation is nested. The diagram at the
top of [From table to features](workflow/data-preparation.md) shows which step works per
sample and which per fold.

## TabPFN and a random forest, one decision rule

Every shipped configuration picks TabPFN and the random forest; the cFMD case study adds
XGBoost ([Learners and tuning](workflow/learners.md)). The random forest
([Breiman 2001](https://doi.org/10.1023/A:1010933404324)) is the usual reference learner
for microbiome tables ([Pasolli et al. 2016](https://doi.org/10.1371/journal.pcbi.1004977);
[Learners in use](introduction.md#learners-in-use)). TabPFN
([Hollmann et al. 2025](https://doi.org/10.1038/s41586-024-08328-6)) has one fixed setting
instead of a search space, so its cost falls at prediction time rather than in tuning
([Where TabPFN fits](introduction.md#where-tabpfn-fits)).

A comparison is fair only if every learner turns probabilities into a class the same way.
By default, every learner predicts the class whose probability, divided by that class's
share of the training samples, is largest (`evaluation.prior_correction: true`), a rule
that suits balanced accuracy ([Brodersen et al. 2010](https://doi.org/10.1109/ICPR.2010.764)).
TabPFN's own version of this correction (`balance_probabilities`) is switched off, so
TabPFN gets no adjustment the other learners lack
([Which category is predicted](workflow/evaluation.md#which-category-is-predicted)). Had
TabPFN kept it on while the random forest and XGBoost decided by the largest probability,
about half of TabPFN's lead over the forest in the cFMD case study, and about three
quarters of its lead over XGBoost, would have come from the rule, not the learner
([The decision rule](cfmd/comparison.md#the-decision-rule)). Under one rule, which
datasets are held out moves the case study's score more than which learner is used
([Per fold](cfmd/comparison.md#per-fold)).

## A failure stops the run

By default (`preprocessing.learner_fallback: false`) the first fit or prediction that
fails stops the run with the learner's own error; a stand-in that answered silently would
put scores made without any taxon under the learner's name. With `learner_fallback: true`
the majority-class stand-in (it ignores the taxa and predicts from the class frequencies
alone) answers for the failed fit, and every such answer is warned about and recorded
([When a fit or a prediction fails](workflow/learners.md#when-a-fit-or-a-prediction-fails)).
What this changed from 1.6.0:
[Wrong numbers without a warning](about/whats-new.md#wrong-numbers-without-a-warning).

## Plain R steps, one configuration file

The analysis is 19 step files in `scripts/steps/`, driven by one plain-text `config.yaml`;
the report template, `analysis/tabflux.qmd`, computes nothing. This gives:

- a header in each step file that says what it takes in, what it does and produces, and
  which steps must run before it;
- a failure that names its step and, once step 03 has made the run folder, keeps that
  step's output, error included, in `report_parts/<step>/output.txt`;
- a report laid out from the saved output, so it can be rebuilt without computing again
  ([Rebuild the report](getting-started/interactive.md#rebuild-the-report));
  `tests/test_runner_fidelity.R` checks that test steps printing and drawing every kind of
  report output give byte-identical HTML through the step runner and as a Quarto notebook;
- any step run by hand in RStudio, Positron or VS Code, after the steps its header names
  ([Run it step by step](getting-started/interactive.md)).

How the wrapper, the step runner and the report template work together:
[How a run flows](workflow/structure.md#how-a-run-flows). Up to 1.6.0 the same code sat in
one Quarto notebook ([What's new in 1.7.0](about/whats-new.md#how-a-run-is-executed)).

## Container and seeds

An R workflow that calls Python through `reticulate` (the R package that runs a Python
interpreter from R) has two runtimes to reproduce, and a rebuild a year later must install
the same versions ([Nüst et al. 2020](https://doi.org/10.1371/journal.pcbi.1008316)). The
image pins both: R packages from a dated CRAN snapshot; `mlr3extralearners` (which holds
the TabPFN learner) and seven packages it needs, none of them on CRAN, at fixed GitHub
commits; and every Python package at a fixed version
([What the image pins](getting-started/installation.md#what-the-image-pins)).

On every pull request, every version tag and every push to `main` that changes more than
the documentation or the helper scripts (`tools/`, `.claude/`), continuous integration
builds the image from scratch on a clean runner (a fresh cloud machine per job), runs the
unit tests inside it and a CPU run of a three-dataset cut of the cFMD demo (346 samples,
three categories) with the random forest. Only a version tag publishes the image, and only
after both checks pass on that commit. A clean runner has no TabPFN licence token, so
these checks never fit TabPFN.

Every stage that draws random numbers, and every learner within it, starts from its own
seed derived from `execution.seed`. A learner's results therefore do not depend on which
other learners run, and a rerun that reuses the run folder gives the same numbers
([Random numbers](workflow/learners.md#random-numbers), which also lists what seeds cannot
fix).

## Only public data in the repository

TabFlux ships code; the configurations of the cFMD demo and case study, whose MetaPhlAn
profiles are downloaded at run time from a pinned cFMD release (v1.3.2;
[The database](cfmd/database.md)); and the input tables of
[the amplicon demo](getting-started/quick-start.md#the-amplicon-demo)
(`config_metaflux_demo.yaml`), made from public reads (BioProject PRJNA562911). TabFlux is
developed and shown on these public data; every run in this documentation uses one of
them.

## What TabFlux is not

It does not assign taxonomy: it starts from a table that already has one. It is not an
AutoML service (a tool that chooses learners and their settings by itself): the learners
and their search spaces are fixed and documented. It does not promise that a microbiome
predicts your outcome. And it does not remove study or batch effects from the data:
grouped evaluation measures how well a model transfers despite them.

## References

1. Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of
   microarray gene-expression data. *PNAS* 99(10):6562–6566.
   <https://doi.org/10.1073/pnas.102102699>
2. Breiman L (2001). Random forests. *Machine Learning* 45:5–32.
   <https://doi.org/10.1023/A:1010933404324>
3. Brodersen KH, Ong CS, Stephan KE, Buhmann JM (2010). The balanced accuracy and its
   posterior distribution. *20th International Conference on Pattern Recognition*,
   3121–3124. <https://doi.org/10.1109/ICPR.2010.764>
4. Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ (2017). Microbiome datasets are
   compositional: and this is not optional. *Frontiers in Microbiology* 8:2224.
   <https://doi.org/10.3389/fmicb.2017.02224>
5. Hollmann N, Müller S, Purucker L, et al. (2025). Accurate predictions on small data
   with a tabular foundation model. *Nature* 637:319–326.
   <https://doi.org/10.1038/s41586-024-08328-6>
6. Nüst D, Sochat V, Marwick B, Eglen SJ, et al. (2020). Ten simple rules for writing
   Dockerfiles for reproducible data science. *PLOS Computational Biology*
   16(11):e1008316. <https://doi.org/10.1371/journal.pcbi.1008316>
7. Pasolli E, Truong DT, Malik F, Waldron L, Segata N (2016). Machine learning
   meta-analysis of large metagenomic datasets: tools and biological insights. *PLOS
   Computational Biology* 12(7):e1004977. <https://doi.org/10.1371/journal.pcbi.1004977>
8. Roberts DR, Bahn V, Ciuti S, et al. (2017). Cross-validation strategies for data with
   temporal, spatial, hierarchical, or phylogenetic structure. *Ecography* 40(8):913–929.
   <https://doi.org/10.1111/ecog.02881>
9. Sinha R, Abu-Ali G, Vogtmann E, et al. (2017). Assessment of variation in microbial
   community amplicon sequencing by the Microbiome Quality Control (MBQC) project
   consortium. *Nature Biotechnology* 35:1077–1086. <https://doi.org/10.1038/nbt.3981>
10. Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model
    selection. *BMC Bioinformatics* 7:91. <https://doi.org/10.1186/1471-2105-7-91>
11. Wirbel J, Zych K, Essex M, et al. (2021). Microbiome meta-analysis and cross-disease
    comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology* 22:93.
    <https://doi.org/10.1186/s13059-021-02306-1>
