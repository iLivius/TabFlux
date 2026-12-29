# Configuration

This page lists every setting of a TabFlux run: the 71 keys of the configuration file in
ten blocks, with their defaults and accepted values, the four shipped configurations, the
keys of older versions that are still read, and the environment variables. A key left
out of the file takes its default without a message; reporting guidelines for machine
learning in biology ask for these choices to be stated with every result
([Walsh et al. 2021](https://doi.org/10.1038/s41592-021-01205-4)). Start with
[The blocks at a glance](#the-blocks-at-a-glance).

## How a config becomes a run

The wrapper (`scripts/run_multi_tax_levels.R`) reads the config named on its command
line (`config.yaml` when none is given) and fills in the built-in default of every key
left out or written with no value. For each level in `dataset.tax_level` it writes a
complete copy, `<config name>_<level>.yaml`, with three keys changed: `dataset.tax_level`
(that level, in lower case; `""` for ASV), `output.run_date` (one date for all levels)
and, for a level missing from a non-empty `importance.levels`, `importance.method: none`.
The steps read that copy through `TABFLUX_CONFIG`; the report names it
(`Config source: …`). Steps run by hand
([Run it step by step](../getting-started/interactive.md)) read the file in
`TABFLUX_CONFIG` as it is, so it must name one level.

Step 03 (Set Parameters) checks the values and creates the run folder in `output.dir`,
named by date, `dataset.id`, `dataset.version`, target and level
([Where a run writes](output.md#where-a-run-writes)). A rerun into an existing run folder
reuses its saved results ([What a rerun reuses](output.md#what-a-rerun-reuses)): give
every experiment its own `dataset.version`. The per-level copies are deleted when the
wrapper ends, and the run folder keeps none (`input_record.csv` and `normalization.json`
record only part of the settings): keep the config file with the results.

The wrapper checks the file before any level runs, and step 02 again for each level. An
unknown key gives a warning naming it (often `did you mean …?`); the setting it was meant
for keeps its default. On/off keys take `true` or `false`, quoted or not. Another value, a
block written as a single value (`importance: none`) or a value outside a listed set
stops the run with a message naming the key
([Troubleshooting](../troubleshooting.md#set-up-and-configuration)). `--check` tests the
file and your data without training a model
([Running on your own data](../getting-started/quick-start.md#running-on-your-own-data)).
In Tables 3–11, "default" applies when the key is left out or blank.

## The blocks at a glance

**Table 1.** The ten blocks: what each decides, the steps that read it (the report
sections where it shows) and whether it can move the scores (the settings to state with
a result).

| block | decides | read in step | changes the scores | explained on |
|---|---|---|---|---|
| `methods` | the learners tuned and compared | 02; 13–15, 19 | yes: which learners are scored, and so which is explained | [Learners and tuning](../workflow/learners.md) |
| `runtime.tabpfn` | TabPFN's Python; the weights' generation | 02; the wrapper | `model_version`, and the environment's TabPFN package | [TabPFN weights](../getting-started/installation.md#tabpfn-weights) |
| `execution` | seed, cores, workers, tuning rule, size limit, logging | 03; 09, 11, 13–15, 18, 19 | `seed`, `tuning_selection`, `term_min`; `num_threads`, `num_jobs` through random and grid search and XGBoost's threads | [Random numbers](../workflow/learners.md#random-numbers), [Parallelism](../workflow/learners.md#parallelism) |
| `dataset` | target, groups, protected attribute, level, positive class, run label | 03–06; most later steps | `target`, `group`, `tax_level`; `positive_class` orients the binary scores; `pta` adds fairness scores | [Grouping and fold size](../workflow/grouping.md), [From table to features](../workflow/data-preparation.md) |
| `input` | training files or a cFMD release; external test set | 03, 05, 18 | yes | [Your own data](../getting-started/your-data.md), [The database](../cfmd/database.md) |
| `preprocessing` | class filter, normalisation, filtering and selection, class balancing, tuning speed, stand-in, calibration | 06, 08–15, 18, 19 | yes; `calibration` only on the external test set; `learner_fallback` only where the stand-in answers | [From table to features](../workflow/data-preparation.md) |
| `output` | where results go, run date, title, author | 03, 04; the wrapper | no | [Output files](output.md) |
| `importance` | explanation method, cost caps, levels | 19; the wrapper (`levels`) | only the importance values | [Explaining a model](../workflow/importance.md) |
| `evaluation` | internal test set, outer folds, nesting, inner folds, decision rule | 09–15, 18 | yes | [Evaluation design](../workflow/evaluation.md) |
| `visualization` | the PCA and t-SNE plots | 07, 12 | no | [The 19 steps](../workflow/structure.md#the-19-steps) |

## The shipped configurations

**Table 2.** How the four shipped configurations differ from the built-in defaults (a
key not listed takes its default in all four; a dash: the key is not in the file).

| key | built-in default | `config.yaml` (template) | `config_cfmd_demo.yaml` (image default) | `config_cfmd_category.yaml` (case study) | `config_metaflux_demo.yaml` (amplicon demo) |
|---|---|---|---|---|---|
| `methods.pick` | `[tabpfn]` | tabpfn, ranger | tabpfn, ranger | tabpfn, ranger, xgboost | tabpfn, ranger |
| `dataset.version` | `v1.0.0` | `v1` | `demo` | `category` | `metaflux_demo` |
| `dataset.target` | `""` | `outcome` | `category` | `category` | `health` |
| `dataset.group` | `""` | `study` | `dataset` | `dataset` | `field` |
| `dataset.tax_level` | `""` | phylum, class, order, family, genus, species | `SGB` | `SGB` | `genus` |
| `dataset.positive_class` | `""` | `""` | `""` | `""` | `Diseased` |
| `input.source` | `files` | `files` | `cfmd` | `cfmd` | `files` |
| training input | - | `counts_path`, `taxa_path`, `meta_path` under `input/` | cFMD v1.3.2, 18 named datasets | cFMD v1.3.2, all datasets (`[]`) | `asv_path` + `meta_path` in `tests/data/metaflux_PRJNA562911/` |
| `input.cfmd.cache_dir` | `input/cfmd_cache` | - | `/work/out/cfmd_cache` | `/work/out/cfmd_cache` | - |
| `preprocessing.min_samples_per_class` | 5 | 5 | 50 | 50 | 10 |
| `preprocessing.smote` | `""` | `""` | `none` | `none` | `none` |
| `preprocessing.calibration` | `platt` | `platt` | `none` | `none` | `none` |
| `evaluation.outer` | `cv` | `lodo` | `cv` | `cv` | `lodo` |
| `evaluation.outer_folds` | 10 | 10 | 3 | 5 | 3 (not used by `lodo`) |
| `execution.future_globals_max_gb` | 2 | 2 | 2 | 4 | 2 |
| `importance.levels` | `[]` | family, genus | `[]` | `[]` | `[]` |
| `importance.shap_max_rows` | 300 | 300 | 100 | 300 | 30 |
| `importance.tabpfn_shap_sample_size` | 10 | 25 | 25 | 25 | 25 |
| `importance.tabpfn_shap_max_rows` | 20 | 100 | 100 | 100 | 30 |
| `output.dir` | `""` | `""` | `/work/out` | `/work/out` | `/work/out` |

`/work/out` is a path inside the container. On a workstation, point `output.dir` (and,
for cFMD, `input.cfmd.cache_dir`) at a writable folder
([RStudio, RStudio Server, Positron](../getting-started/interactive.md#rstudio-rstudio-server-positron)).

## `methods`

`methods.pick` lists the learners to tune and compare: any of `glmnet`, `kknn`, `mlp`,
`ranger`, `svm`, `tabpfn`, `xgboost`, as a list (`[tabpfn, ranger]`) or one line
(`tabpfn, ranger`). Default: `tabpfn` alone. A learner named twice runs once, with a
note. `mlp` and `tabpfn` cannot run together (each loads its own torch library, and one
R session holds one), and `mlp` needs the libtorch backend; either mistake, an empty list
and an unknown name stop step 02
([Learners and tuning](../workflow/learners.md)).

## `runtime.tabpfn`

**Table 3.** Where TabPFN's runtime settings come from, read only when `tabpfn` is
picked: a value in the file wins; a key set to `""` is taken from the variable, then the
fallback.

| key | default | if `""`, taken from | meaning |
|---|---|---|---|
| `conda_root` | `""` | `TABPFN_CONDA_ROOT`, then the conda found through `CONDA_EXE`, the `PATH` or reticulate | the conda installation that holds the environment |
| `env_name` | `tabflux-tabpfn35-gpu` | `TABPFN_ENV_NAME`, then the default | the environment's name, or its full path |
| `python` | `""` | `TABPFN_PYTHON` (the image sets it), then `<conda_root>/envs/<env_name>/bin/python` | pins the interpreter |
| `model_version` | `v3.5` | `TABPFN_MODEL_VERSION`, then the default | `v3.5` or `v2.5`, in quotes; a missing `v` is added, with a note |
| `hf_token` | `""` | read last, after the three token variables (Table 14) | Hugging Face token, v2.x weights only; keep it in `~/.Renviron`, not here |

`conda_root` and `python` default to `""`, so their variables are read also when the key
is left out; `env_name` and `model_version` read theirs only when the file sets them to
`""`. Weights and Prior Labs key:
[TabPFN weights](../getting-started/installation.md#tabpfn-weights).

## `execution`

**Table 4.** The keys of `execution`: how the run is computed, not what it learns.

| key | default | values | meaning |
|---|---|---|---|
| `seed` | 42 | whole number | the global seed; every random draw and each learner is seeded from it ([Random numbers](../workflow/learners.md#random-numbers)) |
| `num_threads` | `auto` | `auto` (any case) or a whole number ≥ 1 | CPU threads of the whole run, shared by the fits running at once ([Parallelism](../workflow/learners.md#parallelism)); `auto` = the cores this R process may use (after container CPU limits, a scheduler's allocation, CPU affinity or `mc.cores`) |
| `num_jobs` | `auto` | `auto` or a whole number ≥ 1 | R worker processes in one tuning, each with its own copy of the data; `auto` = one per group with `dataset.group`, else `evaluation.inner_folds`, at most `num_threads`. Step 09 prints the number and stops when the future package cannot start that many. TabPFN is tuned without workers |
| `future_globals_max_gb` | 2 | GB as a plain number ≥ 0.001, no unit; `.inf` = no limit | the most data one worker process may receive (model, training table, functions); raise it when a run stops naming this key or `future.globals.maxSize`. Step 19 runs SHAP in the main R process when its workers would need more ([Cost, and how to bound it](../workflow/importance.md#cost-and-how-to-bound-it)) |
| `term_min` | 20 | minutes | time cap on the SVM's tuning; the other learners stop when their tuner's schedule ends |
| `tuning_selection` | `one_se` | `one_se`, `max_bacc` | how the final setting is picked from the tuning results ([Two measures and one rule](../workflow/learners.md#two-measures-and-one-rule)) |
| `log_threshold` | `off` | `off`, `fatal`, `error`, `warn`, `info`, `debug`, `trace`, `all`, in quotes (any case) | output of the mlr3 and bbotk (tuning) loggers. With `info` or `debug`, the main process's lines reach only the console, the workers' also `output.txt` and the report |

## `dataset`

**Table 5.** The keys of `dataset`: what is predicted, from which level, and how the
samples are grouped.

| key | default | values | meaning |
|---|---|---|---|
| `id` | `TabFlux` | text in quotes: letters, digits, `.`, `_`, `-` | with `version`, names the run folder, the multi-level folder and, under the default title, the report subtitle |
| `version` | `v1.0.0` | as `id` | your run label, not the TabFlux version; names the run folder, the multi-level folder and the report. An unquoted number (`1.10`) stops the run. Under the same name a rerun reuses saved results, and a run with another target or id replaces the report ([The report](output.md#the-report)) |
| `target` | `""` | a metadata column | the class labels; a name not in the metadata stops step 05. Numbers in it are used as labels, with a note |
| `group` | `""` | a metadata column, or `""` | the grouping column (study, site, field, batch): a group never sits on both sides of a fold; `""` = random folds. A missing column or missing values stop step 05 |
| `pta` | `""` | a metadata column, or `""` | protected attribute for fairness scores, binary targets only (else skipped with a note); must differ from `group` and keep two or more groups after the class filter |
| `tax_level` | `""` | `""`, `ASV`, `SGB`, `phylum`, `class`, `order`, `family`, `genus`, `species`, or a list; any case | the level the counts are aggregated to. `""`, `ASV` (amplicon sequence variant: one exact sequence) and `SGB` (species-level genome bin, MetaPhlAn's species unit) mean none; `SGB` with DNA sequences stops step 05. A list runs one level after another (wrapper only). A rank at which no feature is named stops the wrapper before any level runs ([Aggregation to a taxonomic level](../workflow/data-preparation.md#aggregation-to-a-taxonomic-level)) |
| `positive_class` | `""` | a class label exactly as in the data, in quotes | binary targets: the positive class of the binary scores ([Metrics](output.md#metrics)) and of the per-class SHAP figure. `""` = the smaller class, alphabetically first on a tie. No match after the class filter stops step 06; ignored on more than two classes, with a note |

## `input`

**Table 6.** The keys of `input`: the training tables and the optional external test
set. Relative paths count from the project folder (`/work` in the container).

| key | default | values | meaning |
|---|---|---|---|
| `source` | `files` | `files`, `cfmd` | the paths below, or a public cFMD release rewritten into the same three files ([How TabFlux reads it](../cfmd/database.md#how-tabflux-reads-it)) |
| `counts_path`, `taxa_path`, `meta_path` | `""` | file paths | the three training files ([Your own data](../getting-started/your-data.md)); set `counts_path` and `taxa_path`, or `asv_path`, not both. A missing file stops step 03 |
| `asv_path` | `""` | file path | the single-file layout, in place of `counts_path` and `taxa_path` (the amplicon demo reads MetaFlux's `asv_table_seqs.txt.gz`) |
| `test_counts_path`, `test_taxa_path`, `test_meta_path` | `""` | file paths | the external test set, three-file layout; `test_counts_path` needs `test_meta_path`, and `test_taxa_path` at a rank. Step 03 stops otherwise, and at SGB level ([The external test set](../getting-started/your-data.md#the-external-test-set)) |
| `test_group` | `""` | a test metadata column | scores per group on the external test set |
| `cfmd.ref` | `v1.3.2` | a release tag, with the `v` | pin it; never mix releases (the taxonomy changed in v1.3.0) |
| `cfmd.datasets` | `[]` | dataset names | `[]` = every dataset with a profile in the release; without GitHub access, those in the cache, with a warning. Case-sensitive; an unknown name stops step 03, often with `did you mean …?`; blank entries are ignored |
| `cfmd.completeness_threshold` | 99 | per cent, 0–100, no `%` | drops samples whose profile sums below it (within 0.001 counts as reaching it), with a warning; a value above 0 and up to 1 gets a warning (write 99, not 0.99) |
| `cfmd.min_samples_per_dataset` | 10 | whole number ≥ 0 | drops smaller datasets, counted after the completeness filter: a held-out fold needs samples |
| `cfmd.cache_dir` | `input/cfmd_cache` | folder path | downloads and rewritten files, one folder per release |
| `cfmd.repo`, `cfmd.data_path` | `SegataLab/cFMD`, `cFMD_data` | - | source repository and its data folder; leave as they are |

## `preprocessing`

**Table 7.** The keys of `preprocessing`: what is done to the table before and around the
learners ([From table to features](../workflow/data-preparation.md)).

| key | default | values | meaning |
|---|---|---|---|
| `min_samples_per_class` | 5 | whole number | smaller classes are dropped in step 06, before any fit; the report names them |
| `samples_to_keep` | 1 | fraction, above 0 and ≤ 1 | random share of each class's samples kept, never fewer than `min_samples_per_class`; below 1 only for quick tests |
| `feat_to_keep` | 1 | fraction, above 0 and ≤ 1 | share of taxa kept, the most abundant by summed relative abundance. A sample left with no reads in the kept taxa stops step 06 |
| `smote` | `""` | `""`, `none`, `smote`, `blsmote`, `adasyn`, `balance`, in quotes | class balancing of the training rows; `""` = automatic. With `evaluation.prior_correction: true` (default), `""` stays off and a named method stops the run where balancing would apply ([Class balancing](../workflow/data-preparation.md#class-balancing)) |
| `smote_imbalance_threshold` | 1.5 | ratio, largest / smallest class | balancing applies only above it, and only when every class has at least `min_samples_per_class` samples |
| `filtering` | `minimal` | `minimal`, `varcor`, `infogain`, `true` (= `minimal`), `false` | the filter in front of every learner, only with `selecting: false` (with selection on it is set to `minimal`, with a note). `minimal`: no filter. `varcor` (variance, then Spearman correlation) and `infogain` tune the share of taxa kept. `false` drops robustify (fills missing values, encodes factors, drops constant columns) and z-scoring; class balancing and the fast-tuning row subsample stay, and without balancing no `metrics/final_features.csv` is written ([The graph every learner sits behind](../workflow/learners.md#the-graph-every-learner-sits-behind)) |
| `selecting` | `true` | `true`, `false` | feature selection in step 11 ([Filtering and feature selection](../workflow/data-preparation.md#filtering-and-feature-selection)); off costs time ([Troubleshooting](../troubleshooting.md#memory-workers-and-run-time)) |
| `fast_tuning` | `true` | `true`, `false` | cheaper tuning schedules; off below 500 samples or 25 taxa, whatever the file says, with a note ([Tuning](../workflow/learners.md#tuning)) |
| `learner_fallback` | `false` | `true`, `false` | `true`: the majority-class stand-in answers for a failed fit or prediction, with a warning and a row in `metrics/stand_in_log.csv` ([When a fit or a prediction fails](../workflow/learners.md#when-a-fit-or-a-prediction-fails)) |
| `normalization` | `tss_log` | `none`, `tss`, `tss_log`, `tss_clr` | per-sample depth normalisation ([Depth normalisation](../workflow/data-preparation.md#depth-normalisation)) |
| `pseudocount` | 1e-6 | positive number, proportion scale | added to the relative abundances before the log; used by `tss_log` and `tss_clr` only |
| `relative_to` | `level` | `level`, `all_reads` | the total relative abundances divide by: the sample's reads at the modelled level, or all its reads (the same at ASV and SGB level); used by `tss`, `tss_log` and `tss_clr` ([Which total](../workflow/data-preparation.md#which-total-preprocessingrelative_to)) |
| `calibration` | `platt` | `platt`, `none` | binary targets only (else a note): Platt scaling fitted in step 14 on the best learner's out-of-fold probabilities, applied to the external test set in step 18 ([Calibration](../workflow/evaluation.md#calibration)) |

## `output`

**Table 8.** The keys of `output`: where results go and how the report is titled.

| key | default | values | meaning |
|---|---|---|---|
| `run_date` | `""` | `YYYY-MM-DD`, or `""` | date prefix of the run folder; `""` = the day the run starts, one date for all levels |
| `dir` | `""` | folder path | where run folders, reports and the multi-level folder go; `""` = the project folder. Relative paths count from there; `~` = home folder; created when missing; not writable stops the run. In the container use `/work/out` (the mounted `out/`): left empty, the run stops or its results are lost ([Running on your own data](../getting-started/quick-start.md#running-on-your-own-data)); a `~` path stops a `docker run` and, in the VS Code dev container, points to an unmounted folder |
| `report_title` | `""` | text, no backslash | `""` = "Predicting `<target>` from `<level>`-level profiles" (`<level>` = ASV, SGB or the rank), subtitle "`<id>` · run `<version>`". With your own title, the subtitle reads "Target: `<target>` · Taxonomic level: `<level>` · run `<version>`" |
| `report_author` | `""` | text, no backslash | the "Author" line; `""` = none |

## `importance`

**Table 9.** The keys of `importance`: how step 19 explains the best learner's final model
([Explaining a model](../workflow/importance.md)). Step 03 checks the four SHAP numbers
also when `method` is `none`.

| key | default | values | meaning |
|---|---|---|---|
| `method` | `shap` | `shap`, `perm`, `none` | `perm` cannot explain `mlp` or `tabpfn`: such a best learner gets SHAP, with a warning. `none` skips the step |
| `levels` | `[]` | list of levels | wrapper only: levels not listed run step 19 with `method: none`, with a message; `[]` = all; any case |
| `shap_sample_size` | 100 | whole number ≥ 1 | permutation draws behind each Shapley value |
| `shap_max_rows` | 300 | whole number ≥ 1 | most training samples explained, every learner; cost grows with samples × taxa × `shap_sample_size` (classes add no model calls). To explain all, give at least the number of training samples |
| `tabpfn_shap_sample_size`, `tabpfn_shap_max_rows` | 10, 20 | whole numbers ≥ 1 | the same two for TabPFN, where each explained sample costs a prediction call in a new R process ([Cost, and how to bound it](../workflow/importance.md#cost-and-how-to-bound-it)) |

## `evaluation`

**Table 10.** The keys of `evaluation`: how the scores are estimated
([Evaluation design](../workflow/evaluation.md)).

| key | default | values | meaning |
|---|---|---|---|
| `test_split` | 0 | 0, or a fraction below 0.5 | internal test set, set aside before anything learns: that share of the groups with `dataset.group`, drawn per class otherwise; 0 = none. 0.5 or more stops step 03; a draw with no test sample, or with every sample of a class, stops step 09 ([Is there a test set?](../workflow/evaluation.md#1-is-there-a-test-set)) |
| `outer` | `cv` | `cv`, `repeated_cv`, `subsampling`, `loo`, `lodo` | how the training samples are split for the estimate; with `dataset.group` every strategy keeps whole groups, and `lodo` needs it. Fold count capped by the groups or the rarest class, with a note ([How is the training data scored?](../workflow/evaluation.md#2-how-is-the-training-data-scored)) |
| `outer_folds` | 10 | whole number | folds of `cv`, `repeated_cv`; each `subsampling` split tests 1/`outer_folds` of the samples (groups, with `dataset.group`); unused by `loo`, `lodo` |
| `outer_repeats` | 3 | whole number | repetitions of `repeated_cv`, `subsampling` |
| `nested` | `true` | `true`, `false` | `true`: feature selection and tuning repeated in every outer fold; `false`: done once on all training samples, the folds only refit, and the scores are optimistic ([Nested, or not](../workflow/evaluation.md#3-nested-or-not)) |
| `inner` | `auto` | `auto`, `cv`, `repeated_cv`, `loo` | the resampling inside the tuning (nested folds, final models); `auto` chooses per learner from the groups, the smallest class and the sample count ([The inner loop](../workflow/evaluation.md#4-the-inner-loop)). `loo` without groups refits once per training sample for every setting tried |
| `inner_folds` | 5 | whole number | folds of the inner k-fold; under `auto` with groups, each group is held out once up to max(`inner_folds`, 10) groups, k-fold over groups above that |
| `inner_repeats` | 3 | whole number | repetitions of the inner repeated k-fold |
| `prior_correction` | `true` | `true`, `false` | the decision rule: `true` = default rule (largest probability divided by the class's training frequency), `false` = largest probability. Not combined with class balancing ([Which category is predicted](../workflow/evaluation.md#which-category-is-predicted)) |

## `visualization`

**Table 11.** The keys of `visualization`: only the PCA and t-SNE plots of steps 07 and
12, never the models.

| key | default | values | meaning |
|---|---|---|---|
| `downsample_threshold` | 10000 | whole number | above this many samples the plots draw a random subset |
| `downsample_size` | 1000 | whole number ≥ 1, at most `downsample_threshold` | the subset's size |
| `prevalence_threshold` | 0.05 | fraction, 0 to below 1 | the share of samples a taxon must be present in to enter the plots of step 07; step 12 applies it only with `normalization: "none"` |

## What the report shows

**Table 12.** Report lines that show what a run used: settings decided during the run
(`auto`, `""`) and those that name the results. Amplicon demo (PRJNA562911, genus),
TabFlux 1.7.0; the `input.source` row from the cFMD demo (cFMD v1.3.2, SGB), TabFlux
1.7.0.

| setting | report section (step) | line in the report |
|---|---|---|
| the config file | Methods and Libraries (02) | `Config source: config_metaflux_demo_genus.yaml` |
| `methods.pick` | Methods and Libraries (02) | `Methods selected:`, then `$tabpfn` "TabPFN" and `$ranger` "Random Forest" |
| `runtime.tabpfn` | Methods and Libraries (02) | `TabPFN Python given by TABPFN_PYTHON` (container; conda route: `Using TabPFN env: <name>`), then `Python: 3.12.3`, `tabpfn package: 9.0.0`, `model version: ModelVersion.V3_5`, `TabPFN device: GPU (1 visible)` |
| run folder (`output.*`, `dataset.id`, `version`, `target`, `tax_level`) | Set Parameters (03) | `Created new directory: 2026-12-14_TabFlux_metaflux_demo_target_health_tax_genus_saved_learners`; a rerun: `Using existing directory: …` |
| `input.source: cfmd` | Set Parameters (03) | `Input source: cFMD v1.3.2, 1020 samples x 4494 taxa from 18 datasets` |
| `output.report_title` | title block (04) | `Predicting health from genus-level profiles`, subtitle `TabFlux · run metaflux_demo` |
| `dataset.positive_class` | Preprocess Data (06) | `Positive class: Diseased` |
| `execution.num_jobs: auto` | Define Task (09) | `Parallel workers for tuning the R learners (num_jobs): 9` (one per field, with at least nine cores) |
| `evaluation.*` | Define Task (09) | `Evaluation design: test_split = 0, outer = lodo (9 folds), nested = TRUE, inner = auto` |
| `preprocessing.fast_tuning` | Define Task (09) | `preprocessing.fast_tuning is off: 144 training samples (fewer than 500); the shortcuts pay off only from 25 features and 500 samples.` |
| `preprocessing.smote` | Prepare Modeling Inputs (10) | `Final SMOTE decision: none` (set in the config) |

## Keys from older versions

**Table 13.** Keys of older versions that are still read, so their configs keep working:
the last version that used each, how it is read, and where the translation is announced.

| old key | last used in | read as | note |
|---|---|---|---|
| `split` block | 1.1.x | only without an `evaluation` block: with `dataset.group`, `outer: lodo` and `test_split` = `split.lodo_test_group_ratio` (0.2 if absent); without it, `outer: cv` and `test_split` = 1 - `split.train_ratio` (0.8 if absent); `nested: false` either way | console (wrapper) |
| `evaluation.outer: holdout` (+ `holdout_ratio`) | 1.2.x | `test_split` = 1 - `holdout_ratio` (0.8 if absent); `outer: lodo` with `dataset.group`, `cv` without | console (wrapper) |
| `execution.kfold`, `execution.repeats` | 1.3.x | `evaluation.inner_folds`, `inner_repeats`, unless those are set | console and report |
| `execution.num_jobs: kfold` | 1.3.x | `auto` | none |
| top-level `smote` block | 1.3.x | only `smote.imbalance_threshold`, as `preprocessing.smote_imbalance_threshold` unless that is set | console (wrapper) |
| `methods.pick: all` | 1.3.x | not translated: the run stops with `Unknown methods: all.` | - |
| `dataset.lodo` | 1.4.x | `dataset.group`, unless that is set | console (wrapper) |

Through the wrapper, only the `execution.kfold` note also reaches the report (Methods and
Libraries): the per-level copies already hold the new keys. In a run by hand every note
is in the report. These keys do not count as unknown.

## Environment variables

**Table 14.** The environment variables the wrapper, the steps, the report template or
TabPFN read, and who normally sets them.

| variable | read by | set by | meaning |
|---|---|---|---|
| `TABFLUX_CONFIG` | the step runner, step 02 | the wrapper, per level; you, for a run by hand | the config file; unset = `config.yaml` in the project folder (relative paths count from there; `~` = home folder) |
| `TABFLUX_RUN_DIR` | the step runner (after step 03), the report template | the wrapper; you, as a full path, to rebuild a report | the run folder; the run stops after step 03 if that step made another one ([Rebuild the report](../getting-started/interactive.md#rebuild-the-report)) |
| `TABFLUX_WORKDIR` | step 01 (last resort), the step runner, the report template | the wrapper; you, when a run by hand stops with `Could not resolve the project root`, or for a report template copy kept elsewhere | the project folder (with `config.yaml`, `R/`, `input/`) |
| `TABFLUX_NOTEBOOK_PATH` | step 01 (first place it looks) | the wrapper | a file in the project folder, from which step 01 searches upwards (the name dates from 1.6.0's notebook) |
| `TABFLUX_CHECK` | the step runner, step 02 | the wrapper, with `--check` | `1` = a check: only steps 01 to 10 run, and step 02 installs no R package |
| `TABPFN_CONDA_ROOT`, `TABPFN_ENV_NAME`, `TABPFN_PYTHON`, `TABPFN_MODEL_VERSION` | step 02; the wrapper all but `TABPFN_MODEL_VERSION` | you, in `~/.Renviron`, the project's `.Renviron` or the shell; the image sets `TABPFN_PYTHON` | Table 3 |
| `HF_TOKEN`, `HUGGINGFACE_HUB_TOKEN`, `HUGGING_FACE_HUB_TOKEN` | step 02, which passes the token on under all three names | you; in a container, `docker run -e HF_TOKEN` | Hugging Face token, v2.x weights only. Step 02 reads `~/.Renviron`, the project `.Renviron`, these names in this order, then `runtime.tabpfn.hf_token` |
| `TABPFN_TOKEN` | step 02 (to check), the tabpfn package | you; in the container, `-e TABPFN_TOKEN` | the Prior Labs API key: 3.5 weights in a run that is not interactive |
| `TABPFN_NO_BROWSER` | step 02, the tabpfn package | the image; you, on a workstation | no browser for the licence step: without cached weights and key, step 02 stops |
| `TABPFN_MODEL_CACHE_DIR` | the tabpfn package | the image: `/work/.cache/tabpfn` | where the weights are kept; the `docker run` commands mount it |
| `GITHUB_TOKEN` | step 03, cFMD input only | you (optional) | raises GitHub's limit of 60 anonymous calls an hour for the release listing; a refused token is retried without it, with a note |
| `R_PARALLELLY_MAXWORKERS_LOCALHOST` | the parallelly package | you (optional) | raises its limit of three worker processes per core; the step 09 stop on too many workers names it ([Random numbers](../workflow/learners.md#random-numbers) has an example) |

Leave the `TABFLUX_*` variables out of every `.Renviron` file: R reads it at start, and
its values replace the ones the wrapper sets per level. Put the `TABPFN_*` variables and
the tokens in `~/.Renviron`, the project's `.Renviron` or the shell: in a TabPFN run,
step 02 reads `~/.Renviron` and then the project's file, whose lines win
([TabPFN variables and weights](../getting-started/installation.md#tabpfn-variables-and-weights)).
An empty value (`HF_TOKEN=""`) replaces a working one from the shell or another `.Renviron`;
R skips a bare `HF_TOKEN=`. A VS Code dev container or a plain `docker run` does not read
the host's `~/.Renviron`: export the variable before VS Code starts and rebuild the
container, or pass `docker run -e`. In the dev container, step 02 reads the checkout's
`.Renviron` as `/work/.Renviron`; a `TABPFN_PYTHON` line in it replaces the image's Python.

## References

1. Walsh I, Fishman D, Garcia-Gasulla D, et al. (2021). DOME: recommendations for
   supervised machine learning validation in biology. *Nature Methods* 18:1122–1127.
   <https://doi.org/10.1038/s41592-021-01205-4>
