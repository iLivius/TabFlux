# Rationale

Why the workflow is shaped the way it is.

## Plain R steps, one configuration file

The analysis is 19 plain R scripts, the step files in `scripts/steps/`, driven by a
plain-text `config.yaml`. For each taxonomic level, the wrapper
`scripts/run_multi_tax_levels.R` starts the step runner, `scripts/tabflux_run_level.R`,
which runs the steps in order in one R process. The functions the steps call live in
`R/`, with plain-script tests. The report template, `analysis/tabflux.qmd`, computes
nothing: Quarto turns it into the HTML report, which lays out what each step printed and
drew.

Up to TabFlux 1.6.0 this code sat in the chunks of one Quarto notebook, which computed
while Quarto rendered it. As step files, each step starts with a header that says what
it takes in, what it does and produces, and which steps must run before it. A failed
run names the step that failed and, once step 03 has made the run folder, keeps that
step's log in it, error included. The report is put together from each step's saved
output, so it can be rebuilt without computing again, and it looks as before: each
step's text and figures are laid out as Quarto lays out a chunk's output. Any step can
also be run by hand in RStudio, Positron or VS Code, after the steps its header names,
with every object it makes left in R to inspect.

## The honest estimate is the default

Microbiome classifiers are usually scored by random cross-validation. When the samples
come from several studies, sites or batches, every test sample then has neighbours from
its own study in the training data, and a model can score well by recognising the study
rather than the biology. Name the grouping column in `dataset.group`, and every split
keeps whole groups together whatever fold design `evaluation.outer` asks for; leave
`nested: true`, and feature selection and tuning are repeated inside every fold, on that
fold's training part alone.

Grouped is not the same as leave-one-dataset-out. Both cFMD configurations group by
dataset and then split by k-fold cross-validation over those groups, because most cFMD
datasets hold a single food category: hold one dataset out and you hold out a whole
class, which cannot be scored. Leave-one-dataset-out is the right choice when the studies
are internally mixed, and one option among several otherwise. The
[evaluation design](workflow/evaluation.md) page walks through the choices; the
[grouping](workflow/grouping.md) page says which fold design a compilation can carry.

Nesting is what costs: selection and tuning run once per outer fold instead of once for
the whole run. The inner loop that ranks candidate settings — scores that are never part
of the performance estimate — is k-fold over the groups when there are many of them and
leave-one-group-out when there are few.

## Two learners in every shipped configuration

A random forest is the standard baseline of microbiome classification and gives
interpretable importances. TabPFN is a transformer pre-trained on synthetic tables. Its
weights are not updated on your data: the training samples are passed in as context at
prediction time, and each TabPFN-3.5 prediction averages eight forward passes. It has no
hyperparameters to search, so it is not tuned: its one fixed setting is fitted once on
the training rows, only to check that it runs; its cost is paid at prediction time, on a
GPU. A microbial table after feature selection is far inside TabPFN-3.5's documented
limits of 1,000,000 rows and 20,000 features.

In the cFMD case study, with one decision rule for every learner, these two and XGBoost
are 0.021 apart in balanced accuracy (TabPFN 0.690, XGBoost 0.684, forest 0.669), against
a fold-to-fold standard deviation of 0.13–0.15. Within a fold they are at most 0.08
apart; across folds each spans 0.30–0.37. Which studies are held out moves the score more
than which learner is used ([comparing learners](cfmd/comparison.md)).

## Per-sample depth normalisation, nothing fitted

Sequencing depth varies between samples and systematically between studies. Every
transform TabFlux applies (relative abundance, then a log) is computed sample by sample,
from that sample alone. Nothing is fitted on the training data, so the same function
applies to an external sample, with no route for training information to leak into it.

## Container first

An R workflow that calls Python through `reticulate` has two runtimes to reproduce. The
image pins both. R packages come as precompiled binaries from a date-pinned CRAN
snapshot, apart from `mlr3extralearners` (the TabPFN wrapper) and seven packages it
needs that are not on CRAN either: these eight are compiled from source at fixed GitHub
commits. Every Python package has a fixed version, including the CUDA libraries that
come with PyTorch. Continuous integration builds that image from scratch on a clean
runner, runs the R unit tests inside it, then runs a three-dataset cut of the cFMD demo
on CPU with the random
forest — on every push to `main` and every pull request. A clean runner has no TabPFN
licence token, so this check does not exercise the TabPFN path. One unit test guards the
report itself: the step runner and the report template copy how knitr and Quarto record
and lay out a chunk's output, details that belong to the package versions in the image,
so the test renders the same toy code once as notebook chunks and once through both, and
requires identical HTML.

## Only public data in the repository

TabFlux ships code, a public case study and the input tables of
[the amplicon demo](getting-started/quick-start.md#the-amplicon-demo)
(`config_metaflux_demo.yaml`), made from public reads. The data it was developed on
belong to a separate, unpublished study; the tool does not depend on them.

## What TabFlux is not

It does not assign taxonomy: it starts from a table that already has one. It is not an
AutoML service: the learners and their search spaces are fixed and documented. And it
does not promise that a microbiome predicts your outcome.
