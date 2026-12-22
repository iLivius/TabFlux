# Explaining a model

**What this page covers.** Step 19 (Feature Importance): which taxa the final model of
the best learner relies on and, with SHAP, for which class and in which direction; how
to read the output, what it cannot tell, and what the step costs.

**The problem.** A balanced accuracy says how well a model separates the classes, not
which taxa it uses. TabPFN and tuned forests give no readable rule, and a forest's own
impurity importance is unsigned and biased towards features with many distinct values
([Strobl et al. 2007](https://doi.org/10.1186/1471-2105-8-25)). Shapley values avoid
both limits but are costly: exact values need every subset of the taxa, so they are
estimated by sampling, with thousands of
predictions per explained sample ([Štrumbelj and Kononenko
2014](https://doi.org/10.1007/s10115-013-0679-x)).

**How TabFlux handles it.** Step 19 explains the best learner's final model ([The model
you ship](evaluation.md#the-model-you-ship)) with the iml package ([Molnar et al.
2018](https://doi.org/10.21105/joss.00786)): SHAP values per sample, taxon and class by
default, or permutation importance ([Choosing the method](#choosing-the-method)). Per
class it reports strength and direction as separate numbers ([The per-class
figure](#the-per-class-figure)). Every draw is seeded, and caps on the explained samples
and the draws bound the cost ([Same values on every run](#same-values-on-every-run);
[Cost, and how to bound it](#cost-and-how-to-bound-it)).

## Choosing the method

`importance.method` takes `shap` (the default), `perm` (permutation importance) or
`none` (skip the step). The wrapper (`scripts/run_multi_tax_levels.R`) runs every level
that `importance.levels` leaves out with `none`, with a note in that level's report; the
list applies to every wrapper run, one-level runs included (for a single level, set `[]`
or list it). The step is also skipped, with a warning and a record `importance` in the
run folder's `stand_in.csv`, when the majority-class stand-in answers for the best
model's failed fit: it ignores the taxa, so there is nothing to explain ([When a fit or
a prediction fails](learners.md#when-a-fit-or-a-prediction-fails)).

**Table 1.** What the two methods measure and how.

| | SHAP (`shap`, the default) | permutation importance (`perm`) |
|---|---|---|
| what it measures | how far each taxon moved one sample's predicted probability of each class from the average prediction | how much the classification error on the training samples rises when one taxon's values are shuffled |
| unit and range | probability, -1 to 1 (0.05 = five percentage points) | share of misclassified samples; 0 = no reliance, negative = shuffling did not hurt |
| per sample, per class, with a direction | yes, yes, yes | no: one value per taxon, without direction |
| samples used | up to `shap_max_rows` training samples, drawn with the run seed (TabPFN: also at most `tabpfn_shap_max_rows`) | all training samples |
| random draws | `shap_sample_size` per value (`tabpfn_shap_sample_size` for TabPFN) | 100 shuffles per taxon; median, with 5th and 95th percentiles |
| decision behind it | none: probabilities | the most probable class, without the default rule |
| learners | all seven | the R learners; for `mlp` and `tabpfn` step 19 computes SHAP instead, with a warning |
| output | three CSV files in `metrics/`; figures `importance_shap`, `importance_by_class` | `metrics/permutation_importance.csv`; figure `importance_perm` |

## SHAP

For every explained sample, a SHAP value gives each taxon a share of the difference
between the model's predicted probability of a class for that sample and the average
prediction over all training samples (the background): positive when the taxon pushed
the sample towards the class, negative when away. The value comes from game theory
([Shapley 1953](https://doi.org/10.1515/9781400881970-018)); SHAP is the name under
which such values, here estimated by sampling, explain model predictions ([Lundberg and
Lee 2017](https://doi.org/10.48550/arXiv.1705.07874)).

Only the final model's taxa get values: amplicon demo (PRJNA562911, genus), TabFlux
1.7.0, 100 of the 906 genera, with feature selection on. The final model never saw a
test set. For TabPFN, step 19 explains a copy of the final model, refit on the same
training samples with the same seed and memory-saving settings; if that copy's fit
fails, nothing is explained.

<figure markdown="span">
  ![Diagram: four boxes from final model to the SHAP table; below, a bar chart of the four strongest genera and a scatter plot of one genus's SHAP values against its abundance, falling from left to right.](../assets/diagrams/shap-per-class.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. From SHAP values to the two summaries. Top: the final TabPFN
  model and 30 of the 144 training samples, drawn at random; for each, 2 × 25 draws × 100
  taxa = 5,000 made-up samples, predicted in one model call, give one SHAP value per
  taxon and class (shap_values.csv). Bottom left: mean |SHAP value| per taxon
  (shap_importance.csv). Bottom right: Stenotrophomonas and the class Diseased, one point
  per explained sample; strength = mean |SHAP value| (bar length), direction = sign of
  the Spearman correlation between the genus's value and its SHAP value (bar colour).
  Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0. The signed mean of Stenotrophomonas
  is slightly positive (+0.012) although more of it lowers P(Diseased).</figcaption>
</figure>

The three SHAP tables in `metrics/` are `shap_values.csv` (Table 2),
`shap_importance.csv` (the global ranking: mean |SHAP| over the explained samples and
classes; [Lundberg et al. 2020](https://doi.org/10.1038/s42256-019-0138-9)) and `shap_class_contributions.csv`
(one row per taxon and class, Table 4); columns: [Output files:
Metrics](../reference/output.md#metrics). The figure `importance_shap` shows at most the
30 strongest taxa, with a subtitle naming the full ranking file when taxa are left out.
Class labels are kept as written, spaces and hyphens included.

**Table 2.** One row of `metrics/shap_values.csv`: genus Achromobacter, class Diseased,
in sample SRR10043900. Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0.

| column | value | meaning |
|---|---|---|
| `feature` | Achromobacter | the taxon (model name) |
| `class` | Diseased | the class whose probability is explained |
| `phi` | 0.0013 | the SHAP value |
| `phi.var` | 1.5e-5 | variance of the draws; √(`phi.var` / draws) is the standard error of `phi` |
| `feature.value` | Achromobacter=-6 | iml's label: taxon and the value the model saw |
| `sample_id`, `row_id`, `Sample` | 3, 3, SRR10043900 | position among the training samples, task row, sample name |
| `raw_count`, `proportion` | 0, 0 | reads of the taxon in the sample, and their share of its reads at this level |
| `value_model` | -6 | the value the model saw: log10(0 + 10⁻⁶) under `tss_log` |

A taxon absent from a sample still gets a SHAP value, because its absence moves the
prediction. With 25 draws the standard error of this value is about 0.00077
(√(1.5e-5 / 25)).

The figures show each taxon under its original name; at ASV level (amplicon sequence
variant: one exact sequence) they add the last two ranks its taxonomy names, e.g.
`ASV_a0b1f105f827 (f__Comamonadaceae; g__Variovorax)`. The CSV files keep the model's
column names; `feature_name_map.csv` links model name, original name and figure label.

### Same values on every run

**Table 3.** What step 19 draws at random, and the seed each draw starts from.

| what is drawn | seed | consequence |
|---|---|---|
| the samples explained (only when there are more training samples than the cap) | the run seed | the same samples on every run |
| the refit of the final model, when step 19 refits it (a model read from its `.rds` file; the TabPFN copy for SHAP) | the learner's refit seed, derived from run seed + 200, as in step 14 | the same model as the benchmark's |
| the draws for one explained sample | run seed + 400 + the sample's row id | a value depends only on the model, the data and that sample: not on the other samples, their order or the worker process (a separate R process, Table 5) |
| the shuffles of permutation importance | run seed + 400, then one random stream per taxon | the scores do not depend on the number of workers |

The raw values are saved in the run folder as `<method>_shap_values.rds`, with what they
depend on: training samples and classes, samples explained, draws per value, seed, iml
version, the model's settings and the versions of the R packages it is built with, and
its probabilities on the
training samples (to within 1e-6). A rerun into the same run folder that finds all of
these unchanged reads the values back, saving TabPFN about one model call per explained
sample; otherwise, after a retune for instance, they are computed anew. The report says
which. TabPFN's own code (Python) is not among the versions, so a changed TabPFN shows
in its probabilities; on a GPU its values repeat only as far as the GPU repeats its
arithmetic ([Random numbers](learners.md#random-numbers)).

If the majority-class stand-in answered any prediction that SHAP or permutation
importance made, also in a worker, the report warns and a record `importance` goes to
the run folder's `stand_in.csv` (and so into `metrics/stand_in_log.csv`); SHAP values
are then not saved, so the next run computes them again.

### The per-class figure

A SHAP value is measured against the average prediction, so over the explained samples a
taxon's pushes towards a class and away from it partly cancel: the signed mean
(`mean_phi`) is not a direction, and ranking by it hides the strongest taxa. The figure
and the class table separate strength from direction:

- **strength**, `mean_abs_phi` (bar length): the mean absolute SHAP value, how far the
  taxon moves the class probability on average, up or down.
- **direction**, `direction_rho` (bar colour): the Spearman correlation ([Spearman
  1904](https://doi.org/10.2307/1412159)), over the explained samples, between the
  taxon's value as the model saw it (`value_model`) and its SHAP value for that class.
  Blue: "more of it: higher P(class)" (ρ ≥ 0); red: "more of it: lower P(class)"
  (ρ < 0); grey: "no variation", ρ undefined because the taxon's value or its SHAP value
  is the same in every explained sample, or the taxon has no reads in any.

<figure markdown="span">
  ![Bar chart: ten genera by mean absolute SHAP value for Diseased, red bars for genera whose abundance lowers the probability and blue for those that raise it.](../assets/figures/amplicon_shap_by_class.png){ width="720" loading=lazy }
  <figcaption>Figure 2. The ten genera that move the final TabPFN model's P(Diseased)
  most. Bar length: mean |SHAP value| over the 30 explained training samples
  (probability units, up or down). Colour: blue, more of the genus raises P(Diseased);
  red, it lowers it (sign of the Spearman correlation between the genus's value as the
  model saw it and its SHAP value). Healthy mirrors this panel and is not drawn.
  Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0. Stenotrophomonas, the strongest
  (0.043), lowers P(Diseased) as it becomes more abundant (ρ = -0.81).</figcaption>
</figure>

**Table 4.** Strength, direction and signed mean of the five strongest genera for
Diseased: final TabPFN model, amplicon demo (PRJNA562911, genus), TabFlux 1.7.0
(`metrics/shap_class_contributions.csv`).

| genus | strength (`mean_abs_phi`) | `direction_rho` | direction | signed mean (`mean_phi`) |
|---|---:|---:|---|---:|
| Stenotrophomonas | 0.043 | -0.81 | lower | +0.012 |
| Taibaiella | 0.032 | 0.94 | higher | +0.014 |
| Variovorax | 0.029 | -0.94 | lower | +0.011 |
| Pseudorhodoferax | 0.027 | -0.93 | lower | +0.0086 |
| Duganella--other | 0.021 | -0.93 | lower | +0.0017 |

Columns: the value the model saw is here log10 relative abundance; "lower" / "higher" =
more of the genus lowers / raises P(Diseased). The CSV files write Duganella--other as
`Duganella.other` (`feature_name_map.csv`).

The signed mean is positive even for genera whose direction is "lower". The 30 explained
samples hold 20 Diseased and 10 Healthy; their SHAP values for Diseased add up to about
their predicted P(Diseased) minus the training average, +0.17 on average. So 9 of the
ten strongest genera have a positive signed mean, whatever their direction.

On a binary target the class table holds both classes as mirror rows (same
`mean_abs_phi`, opposite `direction_rho`), and the figure draws one panel with the ten
strongest taxa of the positive class (`dataset.positive_class`); when that is empty, the
smaller class, and with balanced classes the alphabetically first. On a multi-class
target the figure has one panel per class with its five strongest taxa, on a shared x
axis, so bar lengths compare across panels.

### Cost, and how to bound it

**Table 5.** Where step 19 does its work, by learner and `execution.num_threads`.

| learner and setting | SHAP | permutation importance |
|---|---|---|
| R learners (`ranger`, `xgboost`, `glmnet`, `svm`, `kknn`), `num_threads` above 1 | min(`num_threads`, cores, explained samples) worker processes, one thread each; the main R process instead, with a note, when each worker would receive too much | min(`num_threads`, cores) worker processes; stops with a message naming `execution.future_globals_max_gb` when each would receive too much |
| R learners, `num_threads: 1` or one core | the main R process, one sample after another | one worker process |
| `mlp` | the main R process, with `importance.shap_*` | SHAP instead, with a warning |
| `tabpfn` | the main R process, with `importance.tabpfn_shap_*`; one model call per explained sample plus one, about 14 s each in the amplicon demo and 19 s in the case study on the GPU (NVIDIA RTX 4090) of the TabFlux 1.7.0 runs; slower on a CPU | SHAP instead, with a warning |

Columns: cores are what this R process may use (`parallelly::availableCores()`;
[Parallelism](learners.md#parallelism)). TabPFN call times are step 19's time divided by
its calls, the refit of the copy included.

Workers make SHAP up to `num_threads` times faster with the same values (Table 3). Each
runs one thread, so together they use no more threads than there are cores; the main R
process keeps its threads.

**Table 6.** What the model is asked to predict, per method, with the amplicon demo
(PRJNA562911, genus), TabFlux 1.7.0, as example: 100 genera, 144 training samples, 30
explained.

| method | rows predicted | model calls | amplicon demo |
|---|---|---|---|
| SHAP, R learners | explained samples × 2 × `shap_sample_size` × taxa | explained samples + 1 | random forest: 30 × 2 × 100 × 100 = 600,000 rows in 31 calls (computed, not run) |
| SHAP, TabPFN | explained samples × 2 × `tabpfn_shap_sample_size` × taxa | explained samples + 1 | 30 × 2 × 25 × 100 = 150,000 rows in 31 calls (the run reports 31) |
| permutation importance | taxa × 100 × training samples | many; not one per sample | 100 × 100 × 144 = 1,440,000 rows (computed, not run) |

Columns: "rows predicted" counts the made-up samples the model classifies; classes
multiply only the rows of `shap_values.csv`, since one prediction returns every class's
probability. The "+ 1" is one stored prediction on the training samples that answers
every repeated request. For TabPFN the time depends on the number of calls (each starts
a new R process) and on the number of taxa: in the amplicon demo SHAP took 7.1 min with
100 genera and 61.4 min with all 906 (feature selection off), 31 calls each. Total run
time: [Quick start](../getting-started/quick-start.md#the-two-demos-at-a-glance).

**Table 7.** The settings that bound the cost, in the template and the three shipped
configurations (`config_metaflux_demo.yaml`, `config_cfmd_demo.yaml`,
`config_cfmd_category.yaml`); built-in defaults are in
[Configuration](../reference/configuration.md#importance).

| setting | what it bounds | `config.yaml` | amplicon demo | cFMD demo | cFMD case study |
|---|---|---:|---:|---:|---:|
| `importance.levels` | the taxonomic levels that run step 19 at all; empty = every level | `[family, genus]` | `[]` | `[]` | `[]` |
| `importance.shap_sample_size` | draws per SHAP value, all learners but TabPFN: more draws, less noise, proportionally more time | 100 | 100 | 100 | 100 |
| `importance.shap_max_rows` | training samples explained, any learner | 300 | 30 | 100 | 300 |
| `importance.tabpfn_shap_sample_size` | draws per SHAP value for TabPFN (replaces `shap_sample_size`) | 25 | 25 | 25 | 25 |
| `importance.tabpfn_shap_max_rows` | training samples explained for TabPFN, applied after `shap_max_rows` | 100 | 30 | 100 | 100 |
| `execution.num_threads` | worker processes (Table 5) | auto | auto | auto | auto |
| `execution.future_globals_max_gb` | size limit, in GB, for what one worker receives | 2 | 2 | 2 | 4 |

TabPFN explains at most the smaller of `shap_max_rows` and `tabpfn_shap_max_rows`, so
raising `tabpfn_shap_max_rows` alone above `shap_max_rows` has no effect.

Each worker loads every package of the run and holds a copy of the model and the
training table; while it explains a sample it needs iml's table of 2 ×
`shap_sample_size` × taxa rows, one column per taxon. Memory grows with
`shap_sample_size` and with the square of the taxa explained: small with feature
selection (`preprocessing.selecting: true`, as shipped), large without (906 genera in
the amplicon demo). Selection can also keep many taxa: with 904 taxa in the final model
(random forest, SGB level, three cFMD v1.3.2 datasets) and four workers, a run needed more
than 16 GB at 20 draws and 7 GB at 5. Where memory is short, lower `num_threads`,
`shap_sample_size` or the number of taxa.

SHAP's data count twice against `execution.future_globals_max_gb`, so step 19 uses
workers only when the limit exceeds twice their size plus 1 MB; otherwise it falls back
to the main R process (Table 5), with a note giving the value to raise the setting to.
Permutation importance stops instead.

## Permutation importance

`perm` shuffles one taxon's values at a time and records the rise in classification
error, the share of the final model's training samples it misclassifies ([Breiman
2001](https://doi.org/10.1023/A:1010933404324)). The class called is the most probable
one, so this is not balanced accuracy. Each taxon is shuffled 100 times; its score is
the median rise, with the 5th and 95th percentiles; a negative score is noise.
Classification error barely moves for a taxon that matters only to a rare class.

On N training samples the scores move in steps of 1/N, or half a step, so ties are
common, above all with a model that fits its training samples perfectly, such as a
random forest. The report line: `Permutation importance: rise in classification error on
the <N> training samples of the final model, in steps of 1/<N> = … (or half a step); <k>
of <n> taxa share their score with another taxon, and their order among themselves means
nothing.` Taxa are listed by score, then by their 95th percentile, then by name; SHAP
gives a finer ranking. The figure `importance_perm` shows at most the 30 strongest taxa
with their percentile range. Seeds and workers: Tables 3 and 5.

`mlp` and `tabpfn` cannot be explained this way: their fitted model lives outside R (the
network in torch, TabPFN in Python), so it cannot be copied into worker processes, and
TabPFN already uses the GPU or several cores. Step 19 then computes SHAP (Table 1) and
writes the [SHAP files](#shap) instead of `permutation_importance.csv`. With `perm` and
`mlp` or `tabpfn` in `methods.pick`, the report says at the start of the run (step 03)
that this can happen.

## What the values do not say

- They explain the model, not the biology. A high rank is not a cause, and a taxon can
  stand in for a study or a batch the model learned ([Molnar et al.
  2022](https://doi.org/10.1007/978-3-031-04083-2_4)).
- Correlated or compositional taxa share or split the credit, and shuffling one taxon,
  or swapping it in from another sample, builds communities that never occur ([Hooker et
  al. 2021](https://doi.org/10.1007/s11222-021-10057-z); [Aas et al.
  2021](https://doi.org/10.1016/j.artint.2021.103502); [Strobl et al.
  2008](https://doi.org/10.1186/1471-2105-9-307); [Gloor et al.
  2017](https://doi.org/10.3389/fmicb.2017.02224)).
- With feature selection on (the default), only the taxa kept for the final model are
  ranked; a dropped taxon may still carry signal, and the kept taxa change with the
  outer fold and the seed ([How much the selection changes the
  result](data-preparation.md#how-much-the-selection-changes-the-result)).
- The values are computed on the training samples the model was fitted on; how well it
  does on new samples is the estimate's job ([Evaluation design](evaluation.md)).
- Each value carries draw noise. Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0: with
  25 draws, one Stenotrophomonas value has a median standard error of 0.013, against a
  mean |SHAP| of 0.043. The weakest genera (mean |SHAP| about 0.0025, standard error
  about 0.0023) are within their noise, so their order means little.

## Reading the result

The global ranking says which taxa the model uses; the class table and figure say for
which class and in which direction. The case study reads them on seven food categories
([Which taxa](../cfmd/results.md#which-taxa)) and gives what step 19 cost there ([What
the run cost](../cfmd/results.md#what-the-run-cost)).

## References

1. Aas K, Jullum M, Løland A (2021). Explaining individual predictions when features
   are dependent: more accurate approximations to Shapley values. *Artificial
   Intelligence* 298:103502. <https://doi.org/10.1016/j.artint.2021.103502>
2. Breiman L (2001). Random forests. *Machine Learning* 45:5–32.
   <https://doi.org/10.1023/A:1010933404324>
3. Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ (2017). Microbiome datasets are
   compositional: and this is not optional. *Frontiers in Microbiology* 8:2224.
   <https://doi.org/10.3389/fmicb.2017.02224>
4. Hooker G, Mentch L, Zhou S (2021). Unrestricted permutation forces extrapolation:
   variable importance requires at least one more model, or there is no free variable
   importance. *Statistics and Computing* 31:82.
   <https://doi.org/10.1007/s11222-021-10057-z>
5. Lundberg SM, Erion G, Chen H, et al. (2020). From local explanations to global
   understanding with explainable AI for trees. *Nature Machine Intelligence* 2:56–67.
   <https://doi.org/10.1038/s42256-019-0138-9>
6. Lundberg SM, Lee S-I (2017). A unified approach to interpreting model predictions.
   *Advances in Neural Information Processing Systems* 30.
   <https://doi.org/10.48550/arXiv.1705.07874>
7. Molnar C, Bischl B, Casalicchio G (2018). iml: an R package for interpretable machine
   learning. *Journal of Open Source Software* 3:786.
   <https://doi.org/10.21105/joss.00786>
8. Molnar C, König G, Herbinger J, et al. (2022). General pitfalls of model-agnostic
   interpretation methods for machine learning models. In: *xxAI – Beyond Explainable
   AI*, Lecture Notes in Computer Science 13200:39–68.
   <https://doi.org/10.1007/978-3-031-04083-2_4>
9. Shapley LS (1953). A value for n-person games. In: *Contributions to the Theory of
   Games II*, Annals of Mathematics Studies 28, 307–318.
   <https://doi.org/10.1515/9781400881970-018>
10. Spearman C (1904). The proof and measurement of association between two things.
    *The American Journal of Psychology* 15:72–101. <https://doi.org/10.2307/1412159>
11. Strobl C, Boulesteix A-L, Zeileis A, Hothorn T (2007). Bias in random forest
    variable importance measures: illustrations, sources and a solution. *BMC
    Bioinformatics* 8:25. <https://doi.org/10.1186/1471-2105-8-25>
12. Strobl C, Boulesteix A-L, Kneib T, Augustin T, Zeileis A (2008). Conditional
    variable importance for random forests. *BMC Bioinformatics* 9:307.
    <https://doi.org/10.1186/1471-2105-9-307>
13. Štrumbelj E, Kononenko I (2014). Explaining prediction models and individual
    predictions with feature contributions. *Knowledge and Information Systems*
    41:647–665. <https://doi.org/10.1007/s10115-013-0679-x>
