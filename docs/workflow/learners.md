# Learners and tuning

**What this page covers.** The seven learners TabFlux offers, the graph each one is
fitted with, how their settings are searched, chosen and refitted as the final model,
how the work is spread over cores, how random numbers are seeded, and what happens when
a fit or a prediction fails.

**The problem.** Most learners have settings that must be fixed before training, such
as the number of trees or the strength of a penalty, and the best values depend on the
data. Picking the best of many settings is itself a fit: the winning score overstates
how that setting does on new samples
([Varma and Simon 2006](https://doi.org/10.1186/1471-2105-7-91);
[Cawley and Talbot 2010](https://www.jmlr.org/papers/v11/cawley10a.html)). The search
is costly, since every candidate is fitted once per inner fold, in every outer fold of a
nested run (amplicon demo: about 8,500 random-forest fits), and with a few dozen samples
per class two settings' inner scores often differ by less than their spread across
folds.

**How TabFlux handles it.** Each learner is fitted together with its preprocessing as
one graph, tuned and refitted on training samples only
([The graph every learner sits behind](#the-graph-every-learner-sits-behind)). The
search follows the learner's cost: a grid for glmnet, kknn and the SVM, or successive
halving on large data; Hyperband for the random forest; random search for XGBoost and the
MLP; one fixed setting for TabPFN ([Tuning](#tuning)). By default the refitted setting
is the one with the lowest log-loss among those whose balanced accuracy the inner folds
cannot tell apart from the best ([Two measures and one rule](#two-measures-and-one-rule)).
Each learner draws random numbers from its own seed, so its results do not depend on the
other learners in the run ([Random numbers](#random-numbers)).

## The graph every learner sits behind

Each learner picked in `methods.pick` gets its own mlr3 graph, a chain of preprocessing
steps with the learner at its end. In order:

1. robustify, which fills missing values, encodes factors and drops constant columns;
2. the filter of `preprocessing.filtering`, only with `varcor` or `infogain` and only
   with `selecting` off (the default `minimal` adds none);
3. conversion of every taxon to a decimal number;
4. scaling of every taxon to mean 0 and SD 1;
5. class balancing, where step 10 turns it on (the group role is dropped first);
6. under `fast_tuning`, for glmnet, kknn and the SVM only, a class-stratified sample of
   the rows, whose size is the tuning budget;
7. the learner.

With `filtering: false` and `selecting: false`, steps 1 to 4 are left out; with
`selecting: true`, step 10 sets `filtering` to `minimal`. With
`preprocessing.learner_fallback: true` the majority-class stand-in sits behind the whole
graph ([When a fit or a prediction fails](#when-a-fit-or-a-prediction-fails)). The whole
graph is tuned together (the filter shares, SMOTE K and `dup_size` join the learner's
search space) and fitted inside every resampling fold, so no preprocessing step ever sees
a test sample. [From table to features](data-preparation.md) shows where the graph sits
(Figure 1) and explains the filters and balancing
([Filtering and feature selection](data-preparation.md#filtering-and-feature-selection),
[Class balancing](data-preparation.md#class-balancing)).

## The seven learners

**Table 1.** The seven learners `methods.pick` can name, the R package that fits each,
and the publication that describes the method.

| learner | what it is | R package | reference | needs, limits |
|---|---|---|---|---|
| `ranger` | random forest: an ensemble of decision trees, each grown on a bootstrap sample of the training samples, trying a random subset of taxa at each split | ranger | [Breiman 2001](https://doi.org/10.1023/A:1010933404324); [Wright and Ziegler 2017](https://doi.org/10.18637/jss.v077.i01) | – |
| `xgboost` | gradient-boosted trees | xgboost | [Chen and Guestrin 2016](https://doi.org/10.1145/2939672.2939785) | – |
| `glmnet` | penalised logistic regression (elastic net: lasso, ridge or a mix) | glmnet | [Friedman et al. 2010](https://doi.org/10.18637/jss.v033.i01); [Zou and Hastie 2005](https://doi.org/10.1111/j.1467-9868.2005.00503.x) | a fit that does not converge for the weakest penalties keeps the stronger ones; glmnet's own warnings are not printed; a note counts them ([Troubleshooting](../troubleshooting.md)) |
| `svm` | support vector machine | e1071 (LIBSVM) | [Cortes and Vapnik 1995](https://doi.org/10.1007/BF00994018); [Chang and Lin 2011](https://doi.org/10.1145/1961189.1961199) | e1071's own scaling is off; the graph scales the taxa (none with `filtering: false` and `selecting: false`) |
| `kknn` | weighted k-nearest neighbours | kknn | [Hechenbichler and Schliep 2004](https://doi.org/10.5282/ubm/epub.1769) | – |
| `mlp` | a small feed-forward network | mlr3torch (R torch) | – | CPU only; cannot share a run with `tabpfn` (both load a libtorch runtime, and one R session holds one). The container has the CPU backend; on the conda route: `CUDA=cpu Rscript -e 'torch::install_torch()'` |
| `tabpfn` | a transformer pre-trained on synthetic tables; the training table is passed as context at prediction time, and its weights are not updated | mlr3extralearners, with the Python package tabpfn | [Hollmann et al. 2025](https://doi.org/10.1038/s41586-024-08328-6); [Jäger et al. 2026](https://doi.org/10.48550/arXiv.2609.17895) for TabPFN-3.5, the default model | the Python environment and the model weights ([TabPFN weights](../getting-started/installation.md#tabpfn-weights)); a GPU for reasonable run times (a CPU works, much more slowly) |

The template `config.yaml`, the
[amplicon demo](../getting-started/quick-start.md#the-amplicon-demo)
(`config_metaflux_demo.yaml`) and the cFMD demo (`config_cfmd_demo.yaml`) pick `tabpfn`
and `ranger`; the cFMD case study (`config_cfmd_category.yaml`) adds `xgboost`. Package
versions are on [Citation](../about/citation.md).

!!! note "Why there is no LDA or naive Bayes"

    Linear discriminant analysis (LDA) pools one covariance matrix of the taxa over the
    classes, which cannot be inverted with more taxa than samples
    ([Hastie et al. 2009](https://doi.org/10.1007/978-0-387-84858-7), section 4.3).
    Naive Bayes assumes the features are independent given the class, but relative
    abundances sum to a constant and are negatively correlated by construction
    ([Gloor et al. 2017](https://doi.org/10.3389/fmicb.2017.02224)), and its Gaussian
    density fits taxa absent from most samples badly. Both run only when constrained
    until little is left.

## Tuning

Each picked learner is tuned for the final models (step 13, on all training samples)
and, in a nested run, again in every outer fold (step 14, on its training part). The
inner scores only rank settings; the estimate comes from the outer folds
([Evaluation design](evaluation.md#3-nested-or-not)). The methods are reviewed in
[Bischl et al. 2023](https://doi.org/10.1002/widm.1484).

**Table 2.** The settings each learner's tuning searches, with their ranges, and the
settings that stay fixed.

| learner | settings searched (range; scale) | fixed |
|---|---|---|
| `glmnet` | `s` (penalty) 1e-4 to 1, log; `alpha` 0 to 1 (0 ridge, 1 lasso) | – |
| `kknn` | `k` 1 to min(50, rarest class - 1, 60 % of training rows - 1), log; under `fast_tuning` the rarest class and the training rows are first multiplied by 0.1 | – |
| `svm` | kernel polynomial, radial or sigmoid; `cost` 0.01 to 1,000, log; `gamma` 1e-5 to 0.1, log (polynomial, radial); `degree` 1 to 5 (polynomial) | C-classification |
| `ranger` | `num.trees` 100 to 1,000 (the budget); `mtry.ratio` 0.1 to 1 (share of taxa tried per split); `sample.fraction` 0.1 to 1 (share of samples per tree) | – |
| `xgboost` | `eta` 0.01 to 1, log; `max_depth` 1 to 20; `subsample`, `colsample_bytree`, `colsample_bylevel` 0.1 to 1; `lambda`, `alpha` 0.001 to 1,000, log | tree booster; rounds by early stopping (up to 1,000, patience 10) |
| `mlp` | width 32 to 512, log (`fast_tuning`: 32 to 256); depth 1 to 3 (`fast_tuning`: 1 to 2); dropout 0.1 to 0.5; learning rate 1e-4 to 0.01, log | batch size 32; weight decay 0.01; epochs by early stopping (up to 200, patience 10) |
| `tabpfn` | nothing: 8 estimators for 3.x; 4 estimators and softmax temperature 0.9 for 2.x | one setting |

Columns: log means the range is searched on a log scale, so its values are spread evenly
in ratio terms. Under `fast_tuning`, glmnet, kknn and the SVM also tune the share of rows
they are fitted on, 0.1 to 1, as their budget. The preprocessing ranges of Tables 6 and
10 on [From table to features](data-preparation.md) join every learner's space; with
them, TabPFN is tuned on inner folds too.

**Table 3.** How each learner is tuned and refitted: the tuner, how many settings it
scores, when it stops, and how the final model is fitted.

| learner | tuner, default / `fast_tuning` | evaluations, default / `fast_tuning` | stops when | final model |
|---|---|---|---|---|
| `glmnet` | grid, 5 values per setting / successive halving, 3 repetitions | 25 / 90 | grid or schedule done | chosen setting on all rows |
| `kknn` | same | up to 5 / 90 | grid or schedule done | chosen setting on all rows |
| `svm` | same | 155 / 90 | `term_min` (default 20 min) or done | chosen setting on all rows |
| `ranger` | Hyperband, 3 repetitions / 1 | 105 / 35 | schedule done | chosen setting with 1,000 trees |
| `xgboost` | random search | 80 / 40 | that number reached | rounds = mean of the inner folds' early-stopping rounds |
| `mlp` | random search | 80 / 40 | that number reached | epochs = mean of the inner folds' early-stopping epochs |
| `tabpfn` | one setting | 1 | – | one fit on all training rows |

Columns: an evaluation is one setting at one budget, scored on every inner fold;
preprocessing ranges multiply the grid counts. Successive halving scores 16, 8, 4 and 2
settings on 10, 20, 40 and 80 % of the rows (30 per repetition).

The chosen setting is refitted at the top of its budget. The final random forest always
has 1,000 trees: more trees do not hurt a forest, so their number is a budget, not a
setting to tune ([Probst et al. 2019](https://doi.org/10.1002/widm.1301)), and its
setting is chosen among scores at 1,000 trees, so no refit line appears for it. The
fast-mode glmnet, kknn and SVM models are chosen on at most 0.8 of the rows and refitted
on all of them, with the line
`Refit at the top budget: <parameter> = <top> (tuned at <value>)`.

**Hyperband** trains many settings cheaply on a small budget, keeps the better half,
doubles their budget, and repeats ([Li et al. 2018](https://jmlr.org/papers/v18/16-558.html));
each bracket is one run of successive halving
([Jamieson and Talwalkar 2016](https://proceedings.mlr.press/v51/jamieson16.html)). For
the random forest the budget is the number of trees. The schedule always runs to the end:
a cap that stops inside the first bracket would leave every forest at the smallest budget.

**Table 4.** One repetition of the random forest's Hyperband schedule: four brackets;
each step keeps the better half of the settings, rounded down, and doubles their trees.

| bracket | settings started | trees at the start | steps (settings × trees) | evaluations |
|---:|---:|---:|---|---:|
| 1 | 8 | 125 | 8 × 125, 4 × 250, 2 × 500, 1 × 1,000 | 15 |
| 2 | 6 | 250 | 6 × 250, 3 × 500, 1 × 1,000 | 10 |
| 3 | 4 | 500 | 4 × 500, 2 × 1,000 | 6 |
| 4 | 4 | 1,000 | 4 × 1,000 | 4 |

One repetition starts 22 settings and runs 35 evaluations; the default runs three
repetitions (105 evaluations), `fast_tuning` one. In the amplicon demo, the final model's
tuning holds 24, 30, 27 and 24 evaluations at 125, 250, 500 and 1,000 trees, each scored
on the 9 leave-one-field-out inner folds.

**XGBoost and the MLP** are tuned by random search
([Bergstra and Bengio 2012](https://jmlr.org/papers/v13/bergstra12a.html)) over the
ranges of Table 2 (MLP dropout:
[Srivastava et al. 2014](https://jmlr.org/papers/v15/srivastava14a.html)); every MLP is a
stack of equal-width layers. Neither searches its number of boosting rounds or epochs:
each fit early-stops on log-loss over a 20 % validation slice (whole groups when
`dataset.group` is set; [Prechelt 1998](https://doi.org/10.1007/3-540-49430-8_3)), and
the final model is refitted on every row for the mean of the inner folds' stopping
points. XGBoost's `eta` range starts at 0.01: below that, 1,000 rounds cannot move the
model far from its starting score; a log-scale range down to 1e-4 would spend half the
draws there.

**TabPFN** has nothing to search, so its single setting is fitted once on the training
rows, only to check that TabPFN runs (a failure stops the run unless
`preprocessing.learner_fallback` is on), not once per inner fold for a score nothing
uses. If the preprocessing adds ranges of its own, the inner folds are used as for every
other learner. The setting follows `runtime.tabpfn.model_version` (Table 2): for 3.x the
8 estimators are the count stored in the 3.5 checkpoint, and the softmax temperature is
left unset, so the library reads it from the checkpoint (1.0 for 3.5).

`preprocessing.fast_tuning` (Table 3) is decided once per run, in step 09, from the
training samples and taxa before feature selection, and is off below 500 samples or 25
taxa, with a note: off in the amplicon demo (144 samples), on in the cFMD demo (891
samples, 3,953 taxa) and in the cFMD case study (3,680 samples, 7,285 taxa), although
the case study's final model keeps 175 taxa.

### Two measures and one rule

Candidates are scored on balanced accuracy and log-loss at the same time. Under
`evaluation.prior_correction: true` (the default) the balanced accuracy is that of the
prior-corrected decision, the rule the outer folds are scored with
([Which category is predicted](evaluation.md#which-category-is-predicted)). Balanced
accuracy weights every class equally
([Brodersen et al. 2010](https://doi.org/10.1109/ICPR.2010.764)); log-loss is a
strictly proper scoring rule, so it rewards probabilities that match the observed
frequencies ([Gneiting and Raftery 2007](https://doi.org/10.1198/016214506000001437)).
The tuning returns the Pareto front, the settings that no other setting beats on both
counts; under Hyperband and successive halving only the evaluations at the highest budget
reached compete. `execution.tuning_selection` picks one setting of the front:

- `one_se` (default): among the settings whose balanced accuracy is within one paired
  standard error of the best, the one with the lowest log-loss. Paired: the differences
  to the best setting are taken fold by fold on the same inner folds, and a setting is
  within when their mean is at most their standard error. The one-standard-error rule
  goes back to Breiman et al. (1984) and is described in
  [Hastie et al. 2009](https://doi.org/10.1007/978-0-387-84858-7).
- `max_bacc`: the highest balanced accuracy outright, log-loss breaking ties.

**Table 5.** The three settings on the Pareto front of the random forest's tuning for
the amplicon demo's final model, all scored with 1,000 trees on the 9
leave-one-field-out inner folds; Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0.

| mtry.ratio | sample.fraction | balanced accuracy | log-loss | gap to the best (paired SE) | outcome |
|---:|---:|---:|---:|---:|---|
| 0.11 | 0.66 | 0.840 | 0.450 | best | `max_bacc` picks it |
| 0.13 | 0.78 | 0.833 | 0.444 | 0.007 (0.016) | within; lower log-loss than the best: `one_se` picks it |
| 0.22 | 0.98 | 0.819 | 0.438 | 0.021 (0.018) | outside: lowest log-loss of the three, but more than one SE below the best |

Columns: balanced accuracy (prior-corrected), mean over the inner folds, higher is
better, chance 1/2 = 0.500; log-loss, lower is better. Gap: the mean of the nine
fold-by-fold differences to the best setting; paired SE: their standard error.

Step 13 prints the summary:
`Pareto front: 3 setting(s). One-SE rule (paired): best bacc 0.840 (at classif.ranger.num.trees = 1000), 2 within one SE; refitting bacc 0.833 / logloss 0.444 (at classif.ranger.num.trees = 1000)`.
The tuning archive behind it is `ranger_tuned_instance.rds` in the run folder.

<figure markdown="span">
  ![Scatter plot of 105 random-forest tuning evaluations, log-loss against balanced accuracy, shaded by number of trees, with the Pareto front of the 1,000-tree evaluations, the best and the chosen setting ringed, and a side panel of fold-by-fold differences.](../assets/diagrams/tuning-pareto-one-se.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. How the random forest's final setting was chosen in the amplicon demo. Each point is one tuning evaluation on the 9 leave-one-field-out inner folds: x, log-loss (lower is better); y, prior-corrected balanced accuracy (higher is better); shade, the number of trees, from light grey (125) to dark (1,000). Dark line: the Pareto front of the 24 evaluations at 1,000 trees, the only ones that compete, so the higher point at 500 trees is left out. Dark ring: the highest balanced accuracy, the pick of <code>max_bacc</code>; violet ring: the pick of <code>one_se</code> (the default), the lowest log-loss among the settings tied with the best by the fold-by-fold differences in the right panel. Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0.</figcaption>
</figure>

TabPFN's single setting leaves nothing to choose. Feature selection uses a different
one-SE rule ([Filtering and feature selection](data-preparation.md#filtering-and-feature-selection)).
How the decision rule changes the case study's scores is on
[Comparing learners](../cfmd/comparison.md#the-decision-rule).

### The resampling inside the tuning

`evaluation.inner` names the scheme that scores candidate settings, inside the outer
folds and for the final models alike: `auto` picks one per learner; `cv`, `repeated_cv`
or `loo` force it for every learner with settings to compare. Which scheme `auto` picks,
what `loo` costs and what to delete before a rerun after changing the scheme are on
[The inner loop](evaluation.md#4-the-inner-loop).

### Parallelism

`execution.num_threads` is the number of cores the run may use; `execution.num_jobs` is
how many R worker processes tune in parallel. Each random-forest or XGBoost fit gets
`num_threads / num_jobs` threads, rounded up; glmnet, kknn and the SVM use one thread, the
MLP one torch thread. TabPFN always runs in one process, on the GPU when one is visible;
the R learners of the same run still use `num_jobs` workers. Feature selection gives its
random forest and its XGBoost a fifth of `num_threads` each, rounded up. In step 19,
`num_threads` is also the most worker processes permutation importance and SHAP start for
the R learners, one thread each
([Explaining a model](importance.md#cost-and-how-to-bound-it)).

`num_jobs: auto` starts one worker per inner fold, or per group when `dataset.group` is
set (also when the inner resampling has fewer folds, since the tuners score several
settings at a time, each on every inner fold), capped by `num_threads`. In the shipped
runs that is 9 workers in the amplicon demo (9 fields), 18 in the cFMD demo (18
datasets) and 32 in the cFMD case study on a 32-thread machine (57 datasets).

`num_threads: auto` is the number of cores the R process may use as
`parallelly::availableCores()` counts them: every core of the machine, unless a container
CPU limit (`docker run --cpus=8`), a job scheduler's allocation (Slurm, PBS, SGE, LSF),
CPU pinning (`taskset`, `docker run --cpuset-cpus`) or the R option `mc.cores` allows
fewer. A number is used as it is ([Configuration](../reference/configuration.md#execution)).
The future package starts the workers through the parallelly package, which warns when
there are more of them than cores and allows at most three per core; a setting that would
start more stops the run in step 09 (Define Task), before any selection or tuning. A run with TabPFN alone starts no
workers and is not checked.

## What is cached, and how to retune

A rerun into the same run folder reuses each learner's saved tuning archive and final
model, and skips an outer fold whose predictions of every picked learner are saved. To
retune from scratch, change `dataset.version`, or delete `<method>_tuned_instance.rds` and
`<method>_tuned_learner.rds` together with the `outer_fold_*/` folders. Deleting only
`<method>_tuned_learner.rds` refits the chosen setting from the saved archive, without a
new search.

A change to a setting the rerun does not check, such as `fast_tuning`,
`tuning_selection`, `term_min`, `learner_fallback`, `importance.*` or the `methods.*`
settings other than adding a learner, goes unnoticed: the saved tunings and models are
reused without a word. Give every test run its own `dataset.version`, or a later full run
that differs only in such a setting will reuse the cheap models
([Smaller and faster](../getting-started/quick-start.md#smaller-and-faster)).
[What a rerun reuses](../reference/output.md#what-a-rerun-reuses) lists what a rerun
reuses and checks, file by file; [Troubleshooting](../troubleshooting.md#caching-and-reruns)
quotes the messages.

### Random numbers

Tuning and fitting draw random numbers: the inner folds, the settings a tuner tries, the
trees of a forest. Every stage that draws them starts from its own seed, derived from
`execution.seed`: the split into outer folds, the feature selection, the tuning and refits
inside each outer fold, the final models, the samples SHAP explains. In each outer fold and for the final
models, every learner has its own seed too, tied to its name, one for its tuning and one for its
refit. So a learner's results do not depend on the other learners in `methods.pick`, on
their order, or on whether they ran at all (the random forest scores the same alone as
next to TabPFN), and a rerun that reuses the run folder gives the same numbers, final
models and SHAP values included.

How 1.6.0 drew its random numbers is on
[What's new in 1.7.0](../about/whats-new.md#random-numbers). Do not resume a run folder
written by 1.6.0 or earlier; use a new one (change `dataset.version`). A rerun stops
after a change that moves samples between the folds (the seed, the fold settings, the
grouping, samples added or removed), and when a saved fit was made on other data
([What a rerun reuses](../reference/output.md#what-a-rerun-reuses)).

The same numbers need the same settings and the same machine set-up. Seeds cannot fix:

- **The number of cores.** Random search (mlp, xgboost) and grid search (glmnet, kknn and
  svm when `fast_tuning` is off) score their settings in batches, and the batch size
  changes the random draws. Random search uses the largest of 1, 2, 4, 5, 8, 10, 20 and
  40 that is not above `num_jobs`: with 32 workers, XGBoost's 40 settings run in two
  batches of 20 (cFMD case study). Grid search uses `num_threads` divided by `num_jobs`,
  rounded down, at least 1. XGBoost's probabilities can also differ in the last digits
  with the number of threads per fit, again `num_threads / num_jobs`. Under `auto` both
  follow the cores the run may use ([Parallelism](#parallelism)): pin both to a number to
  repeat such a run on another machine. Where a pinned setting means more than three
  workers per core there, the run stops in step 09;
  `docker run -e R_PARALLELLY_MAXWORKERS_LOCALHOST=1,32` raises that limit to 32 per core
  (an example: [Reproducing it](../cfmd/results.md#reproducing-it)). Hyperband (ranger)
  and successive halving (the fast-mode tuner of glmnet, kknn and svm) do not depend on
  the batch size.
- **The SVM time limit.** `term_min` stops the SVM search after a number of minutes, so
  a faster or busier machine tries a different number of settings.
- **Ties without the prior correction.** With `evaluation.prior_correction: false`, a
  sample whose class probabilities tie is labelled at random; probabilities and
  log-loss are unaffected.
- **Versions and hardware.** Other package versions or another TabPFN model can change
  the numbers; the container fixes the versions. The GPU and its driver come from the
  host: on a GPU, TabPFN computes in half precision (16-bit numbers, which keep fewer
  digits), so another GPU, or one nearly full with other jobs, can change its
  probabilities slightly; on the CPU it uses another precision, and its probabilities can
  move a little more, sometimes in the second decimal. A sample close to the boundary
  between two classes can occasionally change its predicted class.

## When a fit or a prediction fails

By default (`preprocessing.learner_fallback: false`) the first fit or prediction that
fails stops the run with the learner's own error; for TabPFN the error starts with
`TabPFN failed (train)` or `TabPFN failed (predict)`, and samples TabPFN returns without
probabilities stop it too.

With `preprocessing.learner_fallback: true` every learner, TabPFN included, has a
**majority-class stand-in** behind its whole graph: mlr3's `classif.featureless`, which
ignores the taxa and gives every sample the class frequencies of the samples it was
fitted on. It answers for every sample of a failed fit's predictions or of a failed
prediction, and for the samples a learner returns without probabilities (for TabPFN,
every sample of that prediction), so one bad setting does not cost hours of tuning. Its
label is the majority class; with `evaluation.prior_correction` (the default) every class
ties after the correction and the label is the first class (for a two-class target, the
positive class), as long as every class was among the samples the stand-in was fitted on:
a class missing there is never named. When the test part holds every class the stand-in
can name, its balanced accuracy is at chance (1 / number of classes) and its AUC 0.5; its
plain accuracy can look good on an unbalanced target. None of these scores are the
learner's.

The stand-in cannot answer for a crash in a learner's compiled code (C, C++, Fortran),
which raises no R error and ends the run. TabPFN is the exception: it runs in an R
process of its own, so a crash there reaches the run as an ordinary error
(`TabPFN failed (train)` or `TabPFN failed (predict)`), which the stand-in answers.

During tuning, the stand-in's answers score the settings whose fits failed, so a broken
setting looks like a chance-level one rather than stopping the run. A learner whose final
model is the stand-in is still benchmarked and scored on the test sets, with a warning,
and feature importance is not computed for it ([Explaining a model](importance.md)).
Every answer is reported where it happens, also in the worker processes of step 19, for
example `tabpfn, outer fold 2, test part: the majority-class stand-in answered for all 12
samples, because the fit failed: …`.

**Table 6.** Where the answers of the majority-class stand-in are recorded.

| record | where | what it holds |
|---|---|---|
| warning in the report | the step where the answer is given | learner, result, what was answered for, and why (example above) |
| `stand_in.csv` | each folder that saves a result: the run folder and each `outer_fold_NN/` | that folder's answers, one row per learner and result |
| `metrics/stand_in_log.csv` | run folder | every answer of the run in one table: `method`, `where`, `answered`, `cause` |
| column `stand_in` of `metrics/fold_metrics.csv` | one row per learner and outer fold | whether the stand-in answered for that fold's test part |
| column `stand_in_folds` of `metrics/benchmark_metrics.csv` | one row per learner | in how many outer folds the stand-in answered for the test part; above 0, the learner's scores are partly the stand-in's. Answers during a nested fold's tuning are only in `stand_in_log.csv` |

The values of each column are on [Output files](../reference/output.md#metrics), the
warnings on [Troubleshooting](../troubleshooting.md#the-majority-class-stand-in). A rerun
into the same run folder reuses the saved tunings and fold predictions, with the
stand-in's answers in them, and reports those answers again, also after
`learner_fallback` is set to `false`
([Caching and reruns](../troubleshooting.md#caching-and-reruns)).

## References

1. Bergstra J, Bengio Y (2012). Random search for hyper-parameter optimization.
   *Journal of Machine Learning Research* 13:281–305.
   <https://jmlr.org/papers/v13/bergstra12a.html>
2. Bischl B, Binder M, Lang M, et al. (2023). Hyperparameter optimization: foundations,
   algorithms, best practices, and open challenges. *WIREs Data Mining and Knowledge
   Discovery* 13(2):e1484. <https://doi.org/10.1002/widm.1484>
3. Breiman L (2001). Random forests. *Machine Learning* 45:5–32.
   <https://doi.org/10.1023/A:1010933404324>
4. Breiman L, Friedman JH, Olshen RA, Stone CJ (1984). *Classification and Regression
   Trees.* Wadsworth.
5. Brodersen KH, Ong CS, Stephan KE, Buhmann JM (2010). The balanced accuracy and its
   posterior distribution. *20th International Conference on Pattern Recognition*,
   3121–3124. <https://doi.org/10.1109/ICPR.2010.764>
6. Cawley GC, Talbot NLC (2010). On over-fitting in model selection and subsequent
   selection bias in performance evaluation. *Journal of Machine Learning Research*
   11:2079–2107. <https://www.jmlr.org/papers/v11/cawley10a.html>
7. Chang C-C, Lin C-J (2011). LIBSVM: a library for support vector machines. *ACM
   Transactions on Intelligent Systems and Technology* 2(3):27.
   <https://doi.org/10.1145/1961189.1961199>
8. Chen T, Guestrin C (2016). XGBoost: a scalable tree boosting system. *KDD 2016*,
   785–794. <https://doi.org/10.1145/2939672.2939785>
9. Cortes C, Vapnik V (1995). Support-vector networks. *Machine Learning*
   20(3):273–297. <https://doi.org/10.1007/BF00994018>
10. Friedman J, Hastie T, Tibshirani R (2010). Regularization paths for generalized
    linear models via coordinate descent. *Journal of Statistical Software*
    33(1):1–22. <https://doi.org/10.18637/jss.v033.i01>
11. Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ (2017). Microbiome datasets
    are compositional: and this is not optional. *Frontiers in Microbiology* 8:2224.
    <https://doi.org/10.3389/fmicb.2017.02224>
12. Gneiting T, Raftery AE (2007). Strictly proper scoring rules, prediction, and
    estimation. *Journal of the American Statistical Association* 102(477):359–378.
    <https://doi.org/10.1198/016214506000001437>
13. Hastie T, Tibshirani R, Friedman J (2009). *The Elements of Statistical Learning*.
    Springer Series in Statistics. <https://doi.org/10.1007/978-0-387-84858-7>
14. Hechenbichler K, Schliep K (2004). Weighted k-nearest-neighbor techniques and
    ordinal classification. Discussion Paper 399, SFB 386, Ludwig-Maximilians-Universität
    München. <https://doi.org/10.5282/ubm/epub.1769>
15. Hollmann N, Müller S, Purucker L, Krishnakumar A, Körfer M, Hoo SB, Schirrmeister RT,
    Hutter F (2025). Accurate predictions on small data with a tabular foundation
    model. *Nature* 637:319–326. <https://doi.org/10.1038/s41586-024-08328-6>
16. Jäger B, et al. (2026). TabPFN-3.5: technical report. arXiv:2609.17895.
    <https://doi.org/10.48550/arXiv.2609.17895>
17. Jamieson K, Talwalkar A (2016). Non-stochastic best arm identification and
    hyperparameter optimization. *AISTATS 2016*, PMLR 51:240–248.
    <https://proceedings.mlr.press/v51/jamieson16.html>
18. Li L, Jamieson K, DeSalvo G, Rostamizadeh A, Talwalkar A (2018). Hyperband: a novel
    bandit-based approach to hyperparameter optimization. *Journal of Machine Learning
    Research* 18(185):1–52. <https://jmlr.org/papers/v18/16-558.html>
19. Prechelt L (1998). Early stopping – but when? In *Neural Networks: Tricks of the
    Trade*, Lecture Notes in Computer Science, 55–69.
    <https://doi.org/10.1007/3-540-49430-8_3>
20. Probst P, Wright MN, Boulesteix A-L (2019). Hyperparameters and tuning strategies
    for random forest. *WIREs Data Mining and Knowledge Discovery* 9(3):e1301.
    <https://doi.org/10.1002/widm.1301>
21. Srivastava N, Hinton G, Krizhevsky A, Sutskever I, Salakhutdinov R (2014). Dropout:
    a simple way to prevent neural networks from overfitting. *Journal of Machine
    Learning Research* 15:1929–1958. <https://jmlr.org/papers/v15/srivastava14a.html>
22. Varma S, Simon R (2006). Bias in error estimation when using cross-validation for
    model selection. *BMC Bioinformatics* 7:91. <https://doi.org/10.1186/1471-2105-7-91>
23. Wright MN, Ziegler A (2017). ranger: a fast implementation of random forests for
    high dimensional data in C++ and R. *Journal of Statistical Software* 77(1):1–17.
    <https://doi.org/10.18637/jss.v077.i01>
24. Zou H, Hastie T (2005). Regularization and variable selection via the elastic net.
    *Journal of the Royal Statistical Society Series B* 67(2):301–320.
    <https://doi.org/10.1111/j.1467-9868.2005.00503.x>
