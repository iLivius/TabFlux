# Explaining a model

`importance.method` decides how the best final model is explained: `shap`, `perm`, or
`none` to skip the step entirely. `perm` cannot run for `mlp` and `tabpfn`; when one of
them is the best model, it is explained with SHAP instead
([below](#permutation-importance)). The step is also skipped, with a warning, when the
best model's fit failed and the majority-class stand-in of
`preprocessing.learner_fallback` answers for it: the stand-in ignores the taxa, so there
is nothing to explain ([When a fit or a prediction fails](learners.md#when-a-fit-or-a-prediction-fails)).

## SHAP

For every explained sample, a Shapley value gives each taxon a share of the difference
between the model's prediction for that sample and the average prediction: positive when
the taxon pushed the sample towards the class being explained, negative when it pushed
away. The values are computed with the `iml` package on the best model from the
benchmark, never on a model that saw a test set.

| file | contents |
|---|---|
| `metrics/shap_values.csv` | long format: one row per explained sample × taxon × class, with the Shapley value (`phi`), the raw count, the proportion and the value the model saw (`value_model`) |
| `metrics/shap_importance.csv` | the global ranking: mean absolute contribution per taxon (`mean_abs_phi`) |
| `metrics/shap_class_contributions.csv` | one row per taxon × class: `mean_phi`, `mean_abs_phi`, `direction_rho`, `direction` |
| `figures/importance_shap.png` | the global ranking as bars |
| `figures/importance_by_class.png` | the most influential taxa of each class, with their direction |

The figures show each taxon under its original name. At ASV level, where the name is an
ID, they add the last two ranks its taxonomy names, so the organism is readable and the
bar can still be traced to the tables: `ASV_a0b1f105f827 (f__Comamonadaceae; g__Variovorax)`,
or `ASV_2743823e7602 (o__Hyphomicrobiales--other; f__Rhizobiaceae)` for an ASV named only to family.
The CSV files keep the model's column names; `feature_name_map.csv` links model name,
original name and figure label.

### Same values on every run

The explained samples are drawn with the run seed, and each sample's random
combinations of the other taxa start from a seed of its own, made from the run seed and
the sample. So the values are the same on every run and do not depend on which other
samples are explained, or on whether they are explained in worker processes (see
[below](#cost-and-how-to-bound-it)). The model explained is the same one too: the final
models are refit with their own seed (see [Random numbers](learners.md#random-numbers)).

The raw values are saved in the run folder as `<method>_shap_values.rds`, with what they
depend on: the training samples and their classes, the samples explained, the number of
draws per Shapley value (`importance.shap_sample_size`, `tabpfn_shap_sample_size` for
TabPFN), the seed, the `iml` version, the model's settings and the versions of the R
packages it is built with, and its probabilities on the training samples. A rerun into
the same run folder that finds all of these unchanged reads the values back instead of
computing them again, which for TabPFN saves about 10 s per explained sample; the report
says so. Change any of them, retune the model for instance, and the values are computed
anew. TabPFN's own code (Python) is not among the versions; a changed TabPFN shows in
its probabilities instead.

With `preprocessing.learner_fallback: true`, a prediction of the model can fail, or
return samples without probabilities, and the stand-in then answers for it. If it
answered any of the predictions SHAP made, the report warns, the answer is recorded in
`metrics/stand_in_log.csv`, and none of the run's values are saved to the `.rds` file, so
the next run computes them again. The same check runs for permutation importance, which
saves nothing. It also sees the predictions made in worker processes, by SHAP (see
[below](#cost-and-how-to-bound-it)) and by permutation importance (see
[below](#permutation-importance)): each answer of the stand-in there is sent back to
the main R process.

### The per-class figure

A Shapley value is measured against the average prediction. Over the explained samples a
taxon's pushes towards a class and away from it largely cancel, so the signed mean
(`mean_phi`) is close to zero even for a taxon that moves the prediction a lot: it is
not a direction, and ranking by it hides the strongest taxa. The figure and the class
table therefore separate strength from direction:

- **strength**, `mean_abs_phi`: the mean absolute Shapley value, how far the taxon moves
  the class probability on average, up or down. It is the bar length.
- **direction**, `direction_rho`: the Spearman correlation, over the explained samples,
  between the taxon's value as the model saw it (`value_model`) and its Shapley value for
  that class. It sets the bar colour: blue for "more of it: higher P(class)" (ρ ≥ 0), red
  for "more of it: lower P(class)" (ρ < 0), grey for "no variation", when the taxon's
  value or its Shapley value is the same in every explained sample and ρ is undefined.

On a multi-class target the figure has one panel per class, each showing that class's
five strongest taxa; the x axis is shared, so bar lengths compare across panels. On a
binary target the two classes mirror each other, so one panel shows the ten strongest
taxa for the positive class. The [case study](../cfmd/results.md#which-taxa) shows the
figure on seven food categories.

!!! note "Why SHAP rather than the forest's own importance"

    Impurity importance says which taxa the model used, not in which direction, and it
    favours abundant features. A Shapley value is a signed contribution per sample, so
    its relation to the taxon's value says whether the taxon is associated with a
    class or with its absence.

### Cost, and how to bound it

Shapley values are computed by permuting features many times per sample, so the cost
grows with samples × taxa × permutations. For the R learners (every learner but `mlp`
and `tabpfn`) with `execution.num_threads` above 1, the explained samples are shared out
to `num_threads` worker R processes, at most one per sample and no more than the cores
the run may use (`parallelly::availableCores()`), which makes SHAP up to `num_threads`
times faster (starting the workers takes a few seconds). The values are the same as when
the samples are explained one after another: each sample starts from its own seed. The
final models are set to one thread each, and every worker starts with
`OMP_NUM_THREADS=1`, so data.table (the table package of mlr3 and iml) uses one thread
there too; otherwise each worker would use half the machine's cores for it, far more
threads in all than there are cores. The main R process keeps its threads.
Memory grows with the number of workers: each
worker loads every package of the run (about 0.4 GB in the container image) and holds
the model and the training table, and while it explains a sample it needs what
explaining one sample takes. That part grows with `shap_sample_size` and with the square
of the number of taxa explained: it is small with feature selection
(`preprocessing.selecting: true`, as in the shipped configs), but on the amplicon demo
at genus level without feature selection (906 taxa) it was about 1.5 GB per worker with
`shap_sample_size: 10`, twice that with 20. Where memory is short, lower `num_threads`,
`shap_sample_size` or the number of taxa. The future package, which sends each worker
what it needs, also refuses to send more than `execution.future_globals_max_gb` (2 GB by
default; it counts what SHAP sends twice). When SHAP's workers would need more, SHAP
explains the samples one after another in the main R process instead: the same values,
more slowly, and a note names the setting to raise. With `num_threads: 1`, and always
for `mlp` and `tabpfn` (see [below](#permutation-importance) for why), SHAP explains the
samples one after another in the main R process. These settings bound the cost:

- `importance.shap_sample_size` (default 100): how many permutation draws back each
  Shapley value — more draws, less noise, proportionally more time.
- `importance.shap_max_rows` (default 300): how many training samples are explained, for
  any learner; the cost grows with samples × taxa × classes.
- `importance.tabpfn_shap_sample_size` (default 10) and `tabpfn_shap_max_rows`
  (default 20): tighter values of the same two for TabPFN. The shipped configs raise
  them to 25 and 100, or to 25 and 30 in the
  [amplicon demo](../getting-started/quick-start.md#the-amplicon-demo)
  (`config_metaflux_demo.yaml`). TabPFN's predictions run through a fresh process per
  call, which makes every call expensive (about 10 s). SHAP on TabPFN makes one call
  per explained sample and taxonomic level, so `tabpfn_shap_max_rows` sets how long it
  takes.
- `importance.levels`: in a multi-level run, restrict the step to the levels you will
  report, e.g. `[family, genus]`. Empty means every level.

## Permutation importance

`perm` shuffles one feature at a time and records how much a metric drops. For the R
learners it is cheaper than SHAP, but it is unsigned: it says a taxon matters, not for
which class. The shuffles are seeded from the run seed, so a rerun gives the same
scores. The work is spread over `execution.num_threads` worker R processes, no more than
the cores the run may use (one with `num_threads: 1`), one thread each as for
[SHAP](#cost-and-how-to-bound-it). Each taxon draws its shuffles from its own random
stream, so the scores do not depend on the number of workers. With
`preprocessing.learner_fallback: true`, the answers the stand-in gives in the workers
are counted too (see [above](#same-values-on-every-run)). When what each worker would
receive is more than `execution.future_globals_max_gb` allows, the run stops with a
message naming that setting: permutation importance cannot run in the main R process
(see below). Output: `metrics/permutation_importance.csv`.

Permutation importance cannot run for `mlp` and `tabpfn`. Their fitted model lives
outside R (the network in torch, TabPFN in Python), so it cannot be copied into worker
processes; TabPFN also already uses the GPU or several cores. Run in the main R
process instead, permutation importance stops on a package conflict ("[conflicted]
set_names found in 2 packages"). When one of them is the best model, step 19 therefore
explains it with SHAP instead, in the main R process, with the SHAP settings above
(`tabpfn_shap_*` for TabPFN). The report says so in a warning, and
the run writes the [SHAP files](#shap) instead of `permutation_importance.csv`. The
best model is known only after the benchmark; with `perm` and `mlp` or `tabpfn` in
`methods.pick`, the report says at the start of the run (step 03) that this can
happen.

## Reading the result

For a binary target the direction is oriented on `dataset.positive_class`. For a
multi-class target the per-class figure and table are the ones to read: the global
ranking says which taxa the model uses, the class table says for which class and in
which direction.
