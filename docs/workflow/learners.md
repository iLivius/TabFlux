# Learners and tuning

## The graph every learner sits behind

Each learner picked in `methods.pick` gets its own mlr3 graph: filters → z-score scaling
→ (class balancing) → learner. The whole graph is tuned together, and it is fitted
inside every resampling fold rather than once on the full data, so no preprocessing
step ever sees a test sample.

| learner | what it is | needs |
|---|---|---|
| `ranger` | random forest: an ensemble of decision trees, each grown on a bootstrap sample and a random subset of features | — |
| `tabpfn` | a transformer pre-trained on synthetic tables (v2.5's default classifier checkpoint is further fine-tuned on real data); the training table is passed as context at prediction time, and its weights are not updated | the Python environment and the model weights; a GPU for reasonable run times (CPU works, much slower) |
| `glmnet`, `kknn`, `svm` | penalised regression, nearest neighbours, support vector machine | — |
| `xgboost` | gradient-boosted trees | — |
| `mlp` | a small feed-forward network through R `torch` | CPU only, and cannot share a run with `tabpfn`: both load a libtorch runtime, and one R session holds one. The container carries the CPU backend; on the conda route install it with `CUDA=cpu Rscript -e 'torch::install_torch()'` |

The template `config.yaml`, the
[amplicon demo](../getting-started/quick-start.md#the-amplicon-demo)
(`config_metaflux_demo.yaml`) and the cFMD demo pick `tabpfn` and `ranger`; the full
cFMD run (`config_cfmd_category.yaml`) adds `xgboost`. The others are selected the same
way, through `methods.pick`.

!!! note "Why there is no LDA or naive Bayes"

    Both assume something a taxa table does not provide. Linear discriminant
    analysis estimates one covariance matrix per class and needs more samples
    per class than features; a profile has hundreds to thousands of taxa and
    tens of samples in the rarest class, so it only runs on PCA scores, and
    even then the number of components has to stay below the rarest class.
    Naive Bayes assumes the features are independent given the class, but
    relative abundances sum to a constant, so they are negatively correlated by
    construction; its Gaussian density also fits a zero-inflated distribution
    badly, since most taxa are absent from most samples. Both can be made to
    run only by constraining them until little is left.

## Tuning

| learner | tuner, default / `fast_tuning: true` |
|---|---|
| `glmnet`, `kknn`, `svm` | grid search, resolution 5 / successive halving on row subsamples |
| `tabpfn` | one setting per model generation, fitted once as a check, see below |
| `ranger` | Hyperband with 3 repetitions / 1 repetition |
| `xgboost`, `mlp` | random search, 80 settings / 40 settings |

**Hyperband** trains many candidate settings cheaply on a small budget, keeps the best
half and doubles their budget, and repeats. For the random forest the budget is the
number of trees, 100 to 1,000, tuned alongside the `mtry` ratio and the sample
fraction. The schedule always runs to the end: a cap that stops inside the first
Hyperband round would leave every forest at the smallest budget.

**XGBoost** is tuned by random search over the learning rate `eta` (0.01–1, log scale),
tree depth (1–20), row and column subsampling, and the L1 and L2 penalties (`alpha`,
`lambda`, 1e-3 to 1e3). The number of boosting rounds is not searched: each fit
early-stops on a 20 % validation slice once log-loss has not improved for 10 rounds, up
to 1,000, and the final model is refit on every row for the mean of the inner folds'
stopping rounds. Below `eta` = 0.01, 1,000 rounds cannot move the model far from its
starting score; a log-scale range reaching down to 1e-4 would spend half the draws there.

**The MLP** is tuned by random search over width, depth, dropout (0.1–0.5) and learning
rate (1e-4 to 1e-2); weight decay is fixed at 0.01. Every network is a stack of equal-width
layers. Under `fast_tuning` the search is 40 settings over width 32–256 and depth 1–2;
otherwise 80 settings over width 32–512 and depth 1–3. Its epoch count is not searched:
each fit early-stops on log-loss over a 20 % validation slice of whole groups, and the
final model is refit on every row for the mean of the inner folds' stopping epochs.

**TabPFN** has nothing to search: every range holds a single value, so the grid collapses
to one setting. That setting is fitted once on the training rows, only to check that
TabPFN runs (a failure stops the run unless `preprocessing.learner_fallback` is on, see
[When a fit or a prediction fails](#when-a-fit-or-a-prediction-fails)), instead of once
per inner fold, which cost about 20 seconds per fold for a score nothing used. If the
preprocessing adds ranges of its own, there are settings to compare and the inner folds
are used as for every other learner. Which setting depends on the model
generation (`runtime.tabpfn.model_version`): four estimators and a softmax temperature of
0.9 for v2.x; for 3.x, eight estimators (the count stored in the 3.5 checkpoint) with the
temperature left unset, so the library reads it from the checkpoint (1.0 for 3.5).

`execution.term_min` is a wall-clock cap used by the SVM only; every other learner stops
when its own schedule is done. `preprocessing.fast_tuning` switches to the cheaper
tuners and is forced off below 500 samples or 25 features, where the shortcuts would
save nothing.

### Two measures and one rule

Candidates are scored on balanced accuracy and log-loss at the same time. The tuning
archive returns the settings that no other setting beats on both counts, and
`execution.tuning_selection` picks one of them:

- `one_se` (default): among the settings whose balanced accuracy is within one standard
  error of the best, the one with the lowest log-loss.
- `max_bacc`: the highest balanced accuracy outright, log-loss breaking ties.

### The resampling inside the tuning

`evaluation.inner` names the scheme used to score candidate settings, inside the outer
folds of a nested run and for the final models alike: `auto` picks one per learner;
`cv`, `repeated_cv` or `loo` force it for every learner with settings to compare (not
for TabPFN's one fixed setting, above). [The inner loop](evaluation.md#4-the-inner-loop)
says what `loo` costs and what to delete before a rerun after changing the scheme.

With `dataset.group` set, whole groups stay together whichever scheme runs. The inner
loop only has to **rank** the candidates — its scores are never part of the performance
estimate:

- at most `max(inner_folds, 10)` groups: leave-one-group-out, one refit per group;
- more than that: k-fold over the groups, `evaluation.inner_folds` of them.

The cFMD category analysis has 57 datasets, so it ranks candidates on five folds of whole
datasets. Leave-one-group-out there would mean 57 refits per evaluated setting, about
2,000 fits for one tuning of the random forest (35 Hyperband evaluations).

Without a grouping column: k-fold (`inner_folds`), or repeated k-fold
(`inner_repeats × inner_folds`) for cheap learners below 500 samples. The fold count drops
to the size of the rarest class when that has `inner_folds` samples or fewer (never below
two folds; the k-fold is then not repeated), so no fold loses a class and leaves balanced
accuracy undefined.

### Parallelism

`execution.num_threads` is what one learner may use internally;
`execution.num_jobs` is how many R processes tune in parallel (`auto` = one worker per
inner fold, or per group when `dataset.group` is set, capped by `num_threads`). With
`dataset.group` set, `auto` counts the groups also when the inner resampling has fewer
folds (k-fold over the groups): random search, Hyperband and successive halving score
several settings at a time, each on every inner fold, so more workers than folds can
still be busy. TabPFN
always runs in one process, on the GPU when one is visible; the R learners are still
tuned with `num_jobs` workers when TabPFN is in the same run. In the feature importance,
`num_threads` is also the most worker R processes permutation importance and SHAP start
for the R learners, each on one thread and never more than the cores the run may use
([Explaining a model](importance.md#cost-and-how-to-bound-it)).

`num_threads: auto` is the number of cores the run's R process may use, as the
parallelly package counts them (`parallelly::availableCores()`): every core of the
machine, unless a limit allows fewer. The limits it reads are a container's CPU limit
(`docker run --cpus=8`), the cores a job scheduler gave the job (Slurm, PBS, SGE, LSF),
the CPUs the process is pinned to (`taskset`, `docker run --cpuset-cpus`) and the R
option `mc.cores`. A number in `num_threads` or `num_jobs` is used as it is. The future
package, which starts the worker processes, warns when there are more of them than the
cores the R process may use, and refuses to start more than three times as many.

## What is cached, and how to retune

A rerun into the same run folder reuses the saved tuning archive and model. To retune
from scratch, bump `dataset.version`, or delete `<method>_tuned_instance.rds` and
`<method>_tuned_learner.rds` together with the `outer_fold_*/` folders: a rerun skips
every outer fold whose predictions are saved in its folder. Deleting only the learner
file refits the best setting from the saved archive without a new search. A saved tuning
made with other inner folds than the run would now draw is not reused: the run stops
and says so ([The inner loop](evaluation.md#4-the-inner-loop)). Give every
test run its own version, or a later full run will silently reuse the cheap models. The
saved SHAP values (`<method>_shap_values.rds`) need no deleting: they are computed again
when the model changes.

### Random numbers

Tuning and fitting draw random numbers: the inner folds, the settings a tuner tries, the
trees of a forest. Every stage that draws them starts from its own seed, derived from
`execution.seed`: the split of the samples into outer folds, the feature selection, the
tuning and refits inside each outer fold, the final models, the samples SHAP explains.
In each outer fold and for the final models, every learner has its own seed too, tied to
its name, one for its tuning and one for its refit. So:

- a learner's results do not depend on the other learners in `methods.pick`, on their
  order, or on whether they ran at all: the random forest scores the same alone as next
  to TabPFN;
- a rerun that reuses the run folder gives the same numbers as the run that
  wrote it, including the final models and their SHAP values.

Up to 1.6.0 the learners of a stage shared one random stream, so adding, removing or
reordering a learner could change the others' results, and a rerun refit the final
models on a different stream. Do not resume a run folder written by 1.6.0 or earlier:
its folds and saved models were drawn the old way; use a new run folder instead
(change `dataset.version`). TabFlux stops with a message when an outer fold's saved
predictions or tuning were made for other samples than the same fold uses now. The same
happens after a change that moves samples between the folds: the seed, the fold
settings, the grouping, or samples added or removed.

The same numbers need the same settings and the same machine set-up. Some things seeds
cannot fix:

- **The number of cores.** Random search (mlp, xgboost) and grid search (glmnet, kknn
  and svm when `fast_tuning` is off) score their settings in batches sized by
  `num_threads` and `num_jobs`, and the batch size changes the random draws: random
  search's batch follows `num_jobs`, grid search's `num_threads` divided by `num_jobs`.
  XGBoost's probabilities can also differ in the last digits with the number of threads
  each fit gets, which is `num_threads` divided by `num_jobs` as well. With `auto`, both
  follow the cores the run may use, which change with the machine and with a CPU limit
  (see [Parallelism](#parallelism)). Pin both to a number to repeat such a run on
  another machine. On a machine with fewer cores, a pinned `num_jobs` of more than three
  workers per core stops the run when the tuning begins;
  `docker run -e R_PARALLELLY_MAXWORKERS_LOCALHOST=1,32` raises that limit to 32 per
  core (an example: [Reproducing it](../cfmd/results.md#reproducing-it)). Hyperband
  (ranger) and successive halving (the fast-mode default for glmnet, kknn and svm) do
  not depend on the batch size. Fast tuning is switched off below 500 samples or 25
  features, whatever the config says.
- **The SVM time limit.** `term_min` stops the SVM search after a number of minutes, so
  a faster or busier machine tries a different number of settings.
- **Ties without the prior correction.** With `evaluation.prior_correction: false`, a
  sample whose class probabilities tie is labelled at random; probabilities and
  log-loss are unaffected.
- **Versions and hardware.** Other package versions or another TabPFN model can change
  the numbers; the container fixes the versions. The GPU and its driver come from the
  host: on a GPU, TabPFN computes in half precision (16-bit numbers, which keep fewer
  digits, for speed), so another GPU or a GPU nearly full with other jobs can change
  its probabilities slightly. On the CPU it uses another precision, and its
  probabilities can move a little more, sometimes in the second decimal. Either way a
  sample close to the boundary between two classes can occasionally change its
  predicted class.

## When a fit or a prediction fails

By default (`preprocessing.learner_fallback: false`) the first fit or prediction that
fails stops the run, with the learner's own error; for TabPFN the error starts with
`TabPFN failed (train)` or `TabPFN failed (predict)`, and samples TabPFN returns without
probabilities stop it too.

With `preprocessing.learner_fallback: true` every learner, TabPFN included, has a
**majority-class stand-in** behind its whole graph: mlr3's `classif.featureless`, which
ignores the taxa and gives every sample the class frequencies of the samples it was
fitted on. When a fit or a prediction fails, the stand-in answers instead, and the run
carries on; one bad setting then does not cost hours of tuning. Its label is the
majority class; with `evaluation.prior_correction` (the default) every class ties after
the correction, and the label is the first class (for a two-class target, the positive
class). Its balanced accuracy is at chance (1 / number of classes) and its AUC 0.5; its
other scores follow from the one class it names, and its plain accuracy can look good on
an unbalanced target. None of them are the learner's. The stand-in answers:

- for every sample of a failed fit's predictions, and of a failed prediction;
- for the samples a learner returns without probabilities (for TabPFN, for every sample
  of that prediction).

The stand-in cannot answer for a crash in a learner's compiled code (C, C++, Fortran)
during a fit or a prediction, which raises no R error: such a crash ends the run, as
with `learner_fallback: false`. TabPFN is the exception: it runs in an R process of its
own, and a crash there reaches the run as an ordinary error (`TabPFN failed (train)` or
`TabPFN failed (predict)`), which the stand-in answers.

Every answer is reported where it happens, also in the worker processes of permutation
importance and SHAP (see [Explaining a model](importance.md)):

- a warning in the report, naming the learner and the result, for example
  `tabpfn, outer fold 2, test part: the majority-class stand-in answered for all 12
  samples, because the fit failed: …`;
- a row in `metrics/stand_in_log.csv`: the learner, the result (tuning, final model, an
  outer fold's test part or, in nested runs, its tuning, the internal or the external
  test set, feature importance), what the stand-in answered for (fits, samples,
  predictions) and why;
- the column `stand_in` of `metrics/fold_metrics.csv` (per outer fold) and
  `stand_in_folds` of `metrics/benchmark_metrics.csv` (per learner); see
  [Output files](../reference/output.md#the-run-folder).

During tuning, the stand-in's answers score the settings whose fits failed, so a broken
setting looks like a chance-level one rather than stopping the run. A learner whose
final model is the stand-in is still benchmarked and scored on the test sets, with a
warning, and feature importance is not computed for it
([Explaining a model](importance.md)).

A rerun into the same run folder reuses the saved tuning and the saved predictions of
finished outer folds, with the stand-in's answers in them, and reports those answers
again, also after `learner_fallback` is set to `false`. To have them made again, use a
new run folder or delete the saved files (see
[Caching and reruns](../troubleshooting.md#caching-and-reruns)).
