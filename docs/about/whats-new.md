# What's new

**What this page covers.** What changed in TabFlux [1.8.0](#new-in-180) and
[1.7.0](#new-in-170), and what to change when upgrading. The
[CHANGELOG](https://github.com/iLivius/TabFlux/blob/main/CHANGELOG.md) has one entry per
change.

## New in 1.8.0

The analysis is that of 1.7.0: both demos gave the same scores and
[SHAP](../workflow/importance.md#shap) values with either version. New are a test before a
run, a record of how each run ended, conda environments with fixed versions, and
instructions with which Claude Code can set up and follow a run.

- **Test a config before a long run.** Add `--check` to the end of the command that starts
  a run. TabFlux then runs steps 01 to 10 of every taxonomic level on your files, all that
  comes before the first model, and ends with `Check passed` or with the message on which
  the run would stop. The results of earlier runs stay as they are
  ([Running on your own data](../getting-started/quick-start.md#running-on-your-own-data)).
- **See how each run ended.** When a run ends, TabFlux adds a row to
  `logs/run_outcome.tsv` in `output.dir`: the time, `success`, `failure` or `stopped`, and
  after a failure or a stop the step, its level and its log
  ([The outcome file](../reference/output.md#the-outcome-file)).
- **Conda environments with fixed versions.** In 1.7.0, an environment made from `conda/`
  took the newest version of most packages, so two made months apart could give different
  numbers. R, Quarto and the R and Python packages now have the versions of the container
  image; the environment for TabPFN v2.5 has a list of its own
  ([What the image pins](../getting-started/installation.md#what-the-image-pins)).
- **Set up and follow a run with Claude Code.** On the conda route,
  [Claude Code](https://claude.com/claude-code), Anthropic's assistant for the command line,
  can check the machine, write the config from your answers to a few questions, start the
  run once you agree, report where it stands or why it stopped, and summarise the results.
  Activate `tabflux-r`, then start `claude` in the repository's top folder. Its
  instructions are in
  [`AGENTS.md`](https://github.com/iLivius/TabFlux/blob/main/AGENTS.md) and `.claude/`; a
  run does not need them.
- **Ctrl+C is reported as a stop.** In 1.7.0, the console showed a run stopped with Ctrl+C
  as a failed one.
- **Fixed: two runs on cFMD at the same time.** cFMD is the
  [food metagenome database](../cfmd/database.md) TabFlux can download. When both runs used
  the same datasets and cache folder, one could read an input file that the other was still
  writing.

**Upgrading from 1.7.0.** Configs, commands and run folders stay valid. Container: change
the image tag to `1.8.0`. Conda: to get the fixed versions, and the Python that the scripts
for Claude Code need, remove the environments and create them again
([Conda](../getting-started/installation.md#conda)).

## New in 1.7.0

**What this section covers.** What changed between TabFlux 1.6.0, released on
29 September 2026, and 1.7.0, released on 23 December 2026, and what to change when
upgrading. Each row links to the page that explains the topic.

**The problem.** In 1.6.0 one Quarto notebook computed the analysis and wrote the
report in the same render: a failed run kept nothing it had printed, and a report could
not be rebuilt without computing everything again. The learners of a stage (one outer
fold, or the final models) shared one random stream, so one learner's results depended
on which others ran. Some inputs and settings gave wrong numbers without a warning.

**How TabFlux handles it.** 1.7.0 runs the analysis as 19 step files, and the report
template only lays out what they saved
([How a run is executed](#how-a-run-is-executed)). Learners, evaluation design,
configuration keys and command stay, with one setting added. Silent errors now stop the
run or are recorded ([Reliability](#reliability),
[Scores and validity](#scores-and-validity)); each learner has its own seeds, and the
image pins every R and Python package ([Reproducibility](#reproducibility)).

### At a glance

**Table 1.** TabFlux 1.6.0
([Antonielli and Pucher 2026](https://doi.org/10.5281/zenodo.23041258)) and 1.7.0 side
by side.

| | 1.6.0 | 1.7.0 |
|---|---|---|
| Analysis code | one Quarto notebook, `analysis/tabflux.qmd`, computes and reports in one render | 19 step files in `scripts/steps/`, run by the step runner `scripts/tabflux_run_level.R`; `analysis/tabflux.qmd` computes nothing |
| Command and configuration | `Rscript scripts/run_multi_tax_levels.R <config>` | the same, plus `preprocessing.relative_to` |
| Learners and evaluation design | seven learners; grouped and nested evaluation | the same |
| Headline score | mean over the outer folds | the same, plus pooled out-of-fold scores |
| Random numbers | one stream per stage | one seed per learner and stage |
| Settings and input files | some checked only when a step used them | checked at the start; a rerun checks saved results against its data and settings |
| Container image | CRAN packages, torch and tabpfn pinned | every R and Python package pinned |
| Demos in the image | cFMD | cFMD and an amplicon demo (16S, field pea root rot) |
| R code (without `tests/` and `conda/install_r_packages.R`); unit tests | 13 files, the notebook included; 9 test files | 34 files (11 helper, 19 step files, the report template included); 13 test files |

### How a run is executed

In 1.6.0, rendering the notebook ran the analysis and wrote the report in one pass. In
1.7.0 the step runner computes and Quarto then lays out the result, for each taxonomic
level (Figure 1).

<figure markdown="span">
  ![Two flow diagrams. 1.6.0: one Quarto render runs the notebook's 19 chunks and writes the report. 1.7.0: the step runner runs 19 step files and saves their output; a Quarto render then lays it out.](../assets/diagrams/engine-160-vs-170.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. How the wrapper runs one taxonomic level in 1.6.0 (top) and 1.7.0 (bottom). Brown boxes are Quarto, teal boxes the step runner. The note under each lane says what a failure leaves (red: 1.6.0, teal: 1.7.0); the last line is the command that rebuilds a report. In 1.7.0 Quarto only lays out what the steps saved under <code>report_parts/</code>, so a report can be rebuilt from a run folder.</figcaption>
</figure>

Chunk *n* became step file *n*, whose header names the chunk; the report section
*Visualize Model Results* is now *Inspect Selected Taxa* (step 12;
[The 19 steps](../workflow/structure.md#the-19-steps)). The move changed no number,
figure or printed line: the step runner runs the code as a Quarto render did (same order,
working folder and R options, no random draws of its own), and a unit test renders the
same toy code both ways and requires byte-identical HTML
([How the report stays the same](../workflow/structure.md#how-the-report-stays-the-same)).

**Table 2.** Tasks that changed for the person running TabFlux.

| task | 1.6.0 | 1.7.0 | see |
|---|---|---|---|
| run an analysis | the wrapper renders the notebook, per level | the wrapper runs the step runner, then renders the report, per level | [How a run flows](../workflow/structure.md#how-a-run-flows) |
| `quarto render analysis/tabflux.qmd` alone | runs the analysis | stops with a message: it only shows a saved run | [Render the report](../getting-started/interactive.md#render-the-report) |
| rebuild a report | needs a full recompute | `TABFLUX_RUN_DIR="<full path of the run folder>" quarto render analysis/tabflux.qmd` | [Rebuild the report](../getting-started/interactive.md#rebuild-the-report) |
| find why a run failed | Quarto's error; messages and warnings lost | `Step <step> failed: <message>`; the step's log in `report_parts/<step>/output.txt` once step 03 has made the run folder | [A level stops](../troubleshooting.md#a-taxonomic-level-stops) |
| run or change the code by hand | notebook chunks | the step files, run in order in one R process | [Step by step](../getting-started/interactive.md) |

### Speed

**Table 3.** Changes that save time. SHAP (rows 2 and 3) explains the final model of the
run's best learner: TabPFN in the case study, the random forest in the cFMD demo
(TabFlux 1.7.0).

| change | applies when | see |
|---|---|---|
| TabPFN's fixed setting is fitted once per training set, not once per inner fold | `tabpfn` with nothing tuned in front of it (not with `filtering: infogain` or `varcor` and `selecting: false`, nor with SMOTE or ADASYN) | [Tuning](../workflow/learners.md#tuning) |
| SHAP asks TabPFN for one prediction per explained sample instead of three; same values | SHAP explains TabPFN | [SHAP](../workflow/importance.md#shap) |
| SHAP explains the R learners in worker processes, one thread each; same values | `execution.num_threads` above 1; not `mlp` or `tabpfn` | [Cost](../workflow/importance.md#cost-and-how-to-bound-it) |
| a rerun reads saved SHAP values back | same run folder, final model, samples and settings | [Same values](../workflow/importance.md#same-values-on-every-run) |

On the same workstation (16-core, 32-thread Threadripper, one NVIDIA RTX 4090), the
cFMD demo (`config_cfmd_demo.yaml`) took 34 min in 1.6.0 and 7 min in 1.7.0, the case
study (`config_cfmd_category.yaml`) 1 h 37 min and 1 h 11 min (1.7.0: whole wrapper
runs, cFMD download already cached; 1.6.0: from its documentation). The runs differ too:
other folds, and the case study's final model keeps 175 taxa in 1.7.0 against 15 in
1.6.0, so SHAP explains more. Amplicon demo run time:
[The two demos at a glance](../getting-started/quick-start.md#the-two-demos-at-a-glance).
Costs: each SHAP worker loads every package of the run, and each file a rerun reads is
read back once after it is written, to check it is complete (for tuning archives, a few
seconds and the memory of the copy).

### Reliability

Some 1.6.0 runs stopped late, several only after the tuning, and reruns reused saved
results that no longer matched their data or settings. 1.7.0 removes late stops, stops
early with a message that names the cause, checks what a rerun reuses, and warns before a
run fails.

#### Runs that stopped

**Table 4.** Situations that stopped a 1.6.0 run.

| situation | 1.6.0 | 1.7.0 | see |
|---|---|---|---|
| a rerun into an existing run folder | stopped in the benchmark | works, after the checks of Table 5 | [Reruns](../reference/output.md#what-a-rerun-reuses) |
| `importance.method: perm` | stopped in step 19 | runs; `mlp` and `tabpfn` get SHAP instead, with a warning | [Permutation](../workflow/importance.md#permutation-importance) |
| `num_threads: auto` under a CPU limit (`docker run --cpus`, Slurm, PBS, SGE, LSF, pinned CPUs) | counted every core; tuning and permutation importance could stop | counts the cores the run may use; a number set above what the machine allows stops in step 09 | [Parallelism](../workflow/learners.md#parallelism) |
| nested, as many inner folds as groups (`evaluation.inner: cv` or `repeated_cv`) | stopped: an inner fold was empty | inner folds lowered to the groups in the training part, with a note | [Inner loop](../workflow/evaluation.md#4-the-inner-loop) |
| `dataset.pta` set, parallel tuning, any `filtering` but `false` or `selecting` on | every tuning fit of the R learners failed | works | [`dataset`](../reference/configuration.md#dataset) |
| a run stopped inside a nested outer fold | the rerun stopped | resumes | [Reruns](../troubleshooting.md#caching-and-reruns) |
| a run stopped while writing a file (Ctrl+C, full disk) | file cut short; the rerun stopped with `error reading from connection` | files written under a temporary name, read back, renamed; a full disk stops with `Could not save <file>: …` | [Reruns](../troubleshooting.md#caching-and-reruns) |
| a final model that cannot be loaded or refit | step 14 went on without it | step 14 stops, naming the learner and any damaged file; with `learner_fallback: true`, a failed refit gets the majority-class stand-in, with a warning and a record | [Reruns](../troubleshooting.md#caching-and-reruns) |
| steps run by hand that stop or are interrupted | worker processes kept running | workers stopped | [Step by step](../getting-started/interactive.md) |

#### Reruns are checked

When data or settings changed after the files were saved, 1.6.0 reused them without a
word; 1.7.0 compares what it can and stops before it overwrites anything.

**Table 5.** What a rerun checks.

| changed | 1.6.0 | 1.7.0 stops in |
|---|---|---|
| input files, or settings that shape the data (`dataset.group`, `preprocessing` keys that change the table, `evaluation.test_split`, `execution.seed`) | models and tunings reused | step 03, naming each difference (`input_record.csv`) |
| `evaluation.inner`, `inner_folds` or `inner_repeats` | old tuning reused | step 09 (nested folds: step 14) |
| `evaluation.nested` | the other design's predictions reported | step 14 (`outer_fold_NN/design.csv`) |
| samples, labels, class order or `dataset.positive_class` of a saved tuning or fold | reused: scores could be credited to another group | step 13 or 14 |
| a second run into the same run folder at once | both wrote; outputs mixed | before step 01 |

Settings a rerun does not compare are reused (an added learner is tuned).
[What a rerun reuses](../reference/output.md#what-a-rerun-reuses) lists the checks;
[Caching and reruns](../troubleshooting.md#caching-and-reruns) the messages.

#### Warnings

**Table 6.** Warnings missing or incomplete in 1.6.0. The first three concern grouped
designs, where a fold can lose a class.

| warning | 1.6.0 | 1.7.0 |
|---|---|---|
| inner folds without a class | never shown | names learner, outer fold and classes, with advice |
| an outer fold without a class | said only that the class is scored wrong | step 09 warns before training and names the learners that will stop |
| a fold that keeps one sample of a class | glmnet stopped: `one multinomial or binomial class has 1 or 0 observations` | a warning; in a grouped run without `learner_fallback`, a class in a single group stops the run in step 10 |
| permutation importance over the size limit | named `future.globals.maxSize` | names `execution.future_globals_max_gb` |

[Grouped designs](../troubleshooting.md#grouped-designs) gives the advice each prints.

#### Other fixes, by theme

**Table 7.** Further fixes found by testing 1.7.0, by theme; most situations existed in
1.6.0, so 1.6.0 runs in them can be affected. The CHANGELOG lists each.

| theme | now stops early or warns | gave wrong results without a warning | see |
|---|---|---|---|
| settings | checked when the config is read; a misspelt or misplaced key gets a warning, often naming the key meant | quoted on/off values misread; an unquoted `dataset.version` 1.10 read as 1.1; a blank list entry selected everything; a learner listed twice ran twice | [Configuration](../reference/configuration.md) |
| TabPFN set-up | step 02 prints the device and the setting that chose the Python, and stops when the weights are neither cached nor downloadable; `runtime.tabpfn` wins over `TABPFN_*` lines in `.Renviron` | - | [TabPFN weights](../getting-started/installation.md#tabpfn-weights) |
| input files | a missing file, a duplicated sample column, text in a count table or a wrong `dataset.positive_class` | IDs such as 001 lost their zeros; shifted rank columns gave a family-level model labelled genus; SILVA 132 prefixes kept and "uncultured" genera pooled | [Your data](../getting-started/your-data.md), [Feature names](../getting-started/your-data.md#how-features-are-named) |
| designs that cannot work | test splits that reserve no sample or a whole class, a single training group, more workers than the machine allows: stop in step 09 or 10, before selection and tuning | - | [Grouped designs](../troubleshooting.md#grouped-designs) |
| feature selection, 10 training samples or fewer | - | could keep a single taxon | [Selection](../workflow/data-preparation.md#filtering-and-feature-selection) |
| external test set | more layouts read; SGB features (species-level genome bins) stop the level in step 03 | training samples scored as independent (now warned) | [External test set](../getting-started/your-data.md#the-external-test-set) |
| cFMD | a failed download names its cause | a partial or damaged cache used without a word | [cFMD](../cfmd/database.md#how-tabflux-reads-it) |
| wrapper and run folders | paths with spaces or `~` work; folders left by a run as root stop it before computing; a level killed from outside (status 137) is named | a rerun kept the earlier run's other files | [A level stops](../troubleshooting.md#a-taxonomic-level-stops), [Reruns](../reference/output.md#what-a-rerun-reuses) |
| report and figures | shows the author and every benchmark column; a backslash in title or author stops the run in step 04 | samples without reads on one PCA point; class labels with spaces renamed in SHAP tables; other plotting errors | [The report](../reference/output.md#the-report) |
| glmnet | convergence warnings become one counted note per tuning and per refit | - | [Tuning](../workflow/learners.md#tuning) |
| installation | a local image build leaves out `.Renviron`, `.env` and R history files | - | [Installation](../getting-started/installation.md) |

### Scores and validity

Learners, evaluation design and decision rule are unchanged, and the step files changed
no number. 1.7.0 numbers differ because of the new seeds (every run, once), the changes
of Table 8, and fixed errors, which change only the runs they affected
([Wrong numbers without a warning](#wrong-numbers-without-a-warning)).

#### Changes that move the numbers

**Table 8.** Changes that move the numbers, and the runs they apply to.

| change | runs affected | 1.6.0 | 1.7.0 | see |
|---|---|---|---|---|
| random seeds | every run, once | one stream per stage | one seed per learner and stage | [Random numbers](#random-numbers) |
| taxa with no reads | taxa found in none of the analysed samples: both cFMD runs, not the amplicon demo | kept, as zeros | dropped in step 06: the case study keeps 7,285 of 7,847 taxa, the cFMD demo 3,953 of 4,494 | [Class filter](../workflow/data-preparation.md#class-filter-and-subsampling) |
| prefilter before RFE (recursive feature elimination) | `preprocessing.selecting: true` (default) | equal information gains in random order, empty taxa included | taxa constant in the training samples left out; ties ordered by variance, then name; seed reset afterwards | [Selection](../workflow/data-preparation.md#filtering-and-feature-selection) |
| Hyperband, successive halving (many settings on a small budget, the best on larger ones) | `ranger` (every shipped config); `glmnet`, `kknn`, `svm` with fast tuning | setting picked over all budgets | picked among the scores at the highest budget reached; printed scores name their budget | [Tuning](../workflow/learners.md#tuning) |
| SVM scaling | `svm` with `filtering: false`, fast tuning or class balancing | e1071 scaled again, except with a constant column | TabFlux's scaling step only; with `filtering: false` the taxa stay unscaled | [Selection](../workflow/data-preparation.md#filtering-and-feature-selection) |
| fairness gaps | binary targets with `dataset.pta` | mean of per-fold gaps | one gap on pooled predictions; a group needs at least 5 samples of the class | [Reported](../workflow/evaluation.md#what-gets-reported) |
| F1 | binary; folds with positives and no positive call | missing | 0 | [Reported](../workflow/evaluation.md#what-gets-reported) |
| tied fold votes | `evaluation.outer: repeated_cv` or `subsampling` | first class in the alphabet | class the averaged probabilities favour | [Run folder](../reference/output.md#the-run-folder) |

The taxa the selection keeps still move with the seed. On both demos the selection cost
no measurable accuracy and made the run much faster
([How much the selection changes the result](../workflow/data-preparation.md#how-much-the-selection-changes-the-result)).

#### Fold means and pooled scores

The headline is still the mean over the outer folds (`metrics/benchmark_metrics.csv`),
which picks the best learner. New: pooled out-of-fold scores, all folds' test
predictions scored together, in `metrics/oof_metrics.csv` and under the benchmark table;
step 14 points to them when fold means mislead
([What gets reported](../workflow/evaluation.md#what-gets-reported)).

#### The case study

**Table 9.** Balanced accuracy on the cFMD case study (cFMD v1.3.2, SGB;
[Carlino et al. 2024](https://doi.org/10.1016/j.cell.2024.07.039);
`config_cfmd_category.yaml`: nested, five grouped outer folds, default decision rule).
Chance level 1/7 = 0.143; higher is better.

| learner | fold mean, 1.6.0 | fold mean, 1.7.0 | change | pooled, 1.6.0 | pooled, 1.7.0 | change |
|---|---:|---:|---:|---:|---:|---:|
| TabPFN | 0.662 ± 0.121 | 0.705 ± 0.129 | +0.043 | 0.593 | 0.766 | +0.173 |
| Random forest | 0.626 ± 0.157 | 0.657 ± 0.138 | +0.031 | 0.591 | 0.718 | +0.127 |
| XGBoost | 0.634 ± 0.103 | 0.681 ± 0.146 | +0.047 | 0.570 | 0.751 | +0.181 |

Columns: *fold mean*: mean ± SD over the five outer folds
(`benchmark_metrics_spread.csv`). *pooled*: all folds' test predictions scored together
(1.6.0: last row of `per_class_recall_oof.csv`; 1.7.0: `oof_metrics.csv`). *change*:
1.7.0 minus 1.6.0. 1.6.0 values: the first table (fold means) and the per-category table
(pooled scores, recall per category) of the
[1.6.0 version of the results page](https://github.com/iLivius/TabFlux/blob/v1.6.0/docs/cfmd/results.md).

The scores moved, but this does not show a better method. The new seeds put other
datasets in the five folds, and every change of a fold mean is smaller than the
fold-to-fold SD of either version (Figure 2). The largest change is in
`fermented_beverages`: 375 of its 422 samples come from one dataset, which 1.7.0 holds
out in another fold; its pooled recall rose from 0.06–0.09 to 0.78–0.91
([Per category](../cfmd/results.md#per-category)). The pooled scores moved more than the
fold means because a pooled score counts each of the seven categories as one seventh,
while a fold mean counts a category only in the folds that test it; this one category
accounts for 0.10–0.12 of each learner's pooled rise of 0.13–0.18 (the category's rise in
recall divided by seven).

<figure markdown="span">
  ![Dot plot of balanced accuracy per outer fold for three learners on the cFMD case study, TabFlux 1.6.0 and 1.7.0: the five folds lie much further apart than the two versions' means.](../assets/diagrams/whatsnew-cfmd-fold-scores.svg){ width="720" loading=lazy }
  <figcaption>Figure 2. Balanced accuracy of each outer fold (dots) and the mean over the five folds (short line), per learner; grey: 1.6.0, teal: 1.7.0; dashed line: chance, 1/7 = 0.143. The dots are not paired: the versions' folds hold out different datasets. cFMD case study (cFMD v1.3.2, SGB; <code>config_cfmd_category.yaml</code>): TabFlux 1.6.0 (per-fold table of <a href="https://github.com/iLivius/TabFlux/blob/v1.6.0/docs/cfmd/results.md">its results page</a>) and TabFlux 1.7.0 (<code>metrics/fold_metrics.csv</code>). The means moved by 0.03–0.05; one learner's folds span 0.23–0.40 in 1.6.0 and 0.28–0.36 in 1.7.0.</figcaption>
</figure>

#### Wrong numbers without a warning

**Table 10.** Errors that gave wrong numbers in 1.6.0 without a warning. Rerun the
affected analyses with 1.7.0.

| runs affected | 1.6.0 | 1.7.0 | see |
|---|---|---|---|
| prefixed taxonomy strings with extra ranks above the genus (SILVA 144, PR2, COI, gyrB, Kraken2) | ranks read by position: the "genus" was another rank | read by prefix (`g__`) | [Aggregation](../workflow/data-preparation.md#aggregation-to-a-taxonomic-level) |
| TabPFN cannot run (no weights or key, a licence error) | the chance-level scores of the majority-class stand-in that answered in its place, reported as TabPFN's | stops in step 02 (weights missing, no key), or later with `TabPFN failed (train)` or `TabPFN failed (predict)`; with `learner_fallback: true`, the recorded stand-in answers, as for every learner | [TabPFN](../troubleshooting.md#tabpfn) |
| `preprocessing.learner_fallback: true` (off by default and in every shipped configuration) with any `filtering` but `false`, or `selecting` on | the stand-in answered for every learner but TabPFN | the learners' own predictions; stand-in answers recorded (Table 15) | [Stand-in](../workflow/learners.md#when-a-fit-or-a-prediction-fails) |
| stand-in answers for samples without probabilities (`learner_fallback: true`; in 1.6.0 also TabPFN's own stand-in) | external predictions and importance could carry another sample's value; external score tables unaffected | rows matched by mlr3's row id | [Run folder](../reference/output.md#the-run-folder) |
| `evaluation.inner` other than `auto` | ignored by the final models | used | [Inner loop](../workflow/evaluation.md#4-the-inner-loop) |
| `smote` or `adasyn` on folds with few samples of the smaller class | rows of missing values: ranger and xgboost fitted on them, the others stopped | K lowered; a fold with a single such sample (`adasyn`: two or fewer) left unbalanced, with a note | [Balancing](../workflow/data-preparation.md#class-balancing) |
| `smote: blsmote` where it balances (binary target, uneven classes, `evaluation.prior_correction: false`) | its tuned setting had no effect | stops in step 10, suggesting `smote`, `adasyn` or `balance` | [Balancing](../workflow/data-preparation.md#class-balancing) |
| every run: printed "Out-of-fold accuracy per true class" | counts shown as accuracy | accuracy | - |

Table 7 lists more, by theme.

### Reproducibility

A learner's results no longer depend on which others run, and a rerun gives the same
numbers. The one-time cost: 1.6.0 numbers are not reproduced exactly
([The case study](#the-case-study)).

#### Random numbers

**Table 11.** How the random numbers are drawn. A stage is one outer fold, or the final
models.

| | 1.6.0 | 1.7.0 |
|---|---|---|
| learners of a stage | one shared stream, in turn | own seeds for tuning and refit, from the stage seed and the learner's name |
| outer folds | depended on earlier plots' draws | own seed |
| adding, removing or reordering learners | could change the others' results | changes nothing for the others |
| a rerun into the same run folder | refit on another stream | same numbers, SHAP included |
| SHAP and permutation importance | no seeds of their own | a seed per explained sample; permutation importance seeded |

The number of cores, the SVM time limit and the hardware can still change numbers
([Random numbers](../workflow/learners.md#random-numbers);
[Reproducing it](../cfmd/results.md#reproducing-it)).

#### The container image

**Table 12.** Package versions each image fixes.

| software | 1.6.0 image | 1.7.0 image |
|---|---|---|
| R and CRAN packages | R 4.5.3; Posit snapshot of 15 September 2026 | the same |
| torch and tabpfn | 2.9.1 and 9.0.0 | the same |
| other Python packages | newest on the build day | the 1.6.0 image's (`conda/python_constraints.txt`) |
| mlr3extralearners and the seven mlr-org packages it needs that are not on CRAN | r-universe, as on the build day | fixed GitHub commits, the 1.6.0 image's code (`conda/install_r_packages.R`) |
| Ubuntu system libraries | not pinned | not pinned |

Outside the image, 1.7.0's `conda/install_r_packages.R` still installed mlr3extralearners
from r-universe; since 1.8.0 the conda environments have the image's versions
([New in 1.8.0](#new-in-180)). Versions: [Package versions](citation.md#package-versions).

### Shared reports and files

Reports are shared, and full paths often contain a user name. In 1.7.0 none of the
outputs in Table 13 gives a full path; error messages and console lines keep them, to name
the file to fix, and do not reach the report.

**Table 13.** What a report and the run manifest show.

| output | 1.6.0 | 1.7.0 |
|---|---|---|
| TabPFN's Python, in the report | `py_config()` listing with paths | versions of Python, numpy, tabpfn and the model; the environment's name, or the setting that gave the Python |
| a reused model (step 14) | full path | file name, e.g. `ranger_tuned_learner.rds` |
| TabFlux's notes (`Config source:`, `Saved metric exports to:` …) | not in the report | in the report, with paths inside the run folder |
| the wrapper's one-level config | `tabflux_<level>_<random>.yaml` | `<config name>_<level>.yaml` |
| `multi_tax_run_manifest.csv` | full paths | paths from its own folder |

### New for users

**Table 14.** New in the demos, the configuration and the report.

| what | in 1.7.0 | see |
|---|---|---|
| amplicon demo, `config_metaflux_demo.yaml` | healthy against root-rot field pea: 16S V4 ASVs (amplicon sequence variants: one exact sequence each) made by MetaFlux v2.7.0 ([Antonielli 2026](https://doi.org/10.5281/zenodo.24714663)) from PRJNA562911 ([Hossain et al. 2021](https://doi.org/10.1007/s11104-020-04779-8)); 144 samples, 9 fields held out in turn, genus level; data in the repository and image | [Amplicon demo](../getting-started/quick-start.md#the-amplicon-demo) |
| `preprocessing.relative_to` | what relative abundances divide by: `level` (the sample's reads at the modelled level; default, as before) or `all_reads` (every read) | [Which total](../workflow/data-preparation.md#which-total-preprocessingrelative_to) |
| notes and warnings in the report | config read, reads kept at the rank, taxa selected, skipped sections, stand-in and missing-class warnings | [By hand](../getting-started/interactive.md#by-hand-and-scripted) |
| per-group table | balanced accuracy, recall, specificity and AUC per held-out group (log-loss when scored); 1.6.0 had accuracy and balanced accuracy | [Reported](../workflow/evaluation.md#what-gets-reported) |
| reads kept at the rank | spread across samples, median share per class | [Aggregation](../workflow/data-preparation.md#aggregation-to-a-taxonomic-level) |
| organism names in importance figures | ASV: ID plus the last two named ranks, e.g. `ASV_a0b1f105f827 (f__Comamonadaceae; g__Variovorax)`; ranks: the original name (`Duganella--other`) | [SHAP](../workflow/importance.md#shap) |

#### New and changed output files

**Table 15.** Files and columns a script reading TabFlux output may meet for the first
time; [Output files](../reference/output.md) describes each.

| file or column | status | what it holds |
|---|---|---|
| `report_parts/<step>/` | new | what each step printed and drew; the report reads it |
| `metrics/oof_metrics.csv` | new | pooled out-of-fold scores per learner |
| `metrics/final_features.csv` | new | the taxa each final model used (the report prints up to 50 per model) |
| `input_record.csv`; `outer_fold_NN/design.csv` | new | what a rerun compares: input checksums and data settings; each fold's design, data fingerprint and class order |
| `<run folder>.lock/` | new, temporary | exists while the wrapper runs; a second run stops on it |
| `metrics/stand_in_log.csv`; `stand_in.csv` per folder | new | every stand-in answer: learner, where, why |
| `stand_in` (`fold_metrics.csv`), `stand_in_folds` (`benchmark_metrics.csv`) | new columns | where the stand-in answered for test predictions |
| `<method>_shap_values.rds` | new | raw SHAP values, read back by a rerun |
| `feature_label` in `feature_name_map.csv` | new column | the label the figures show |
| `metrics/per_class_recall_oof.csv` | changed | last row `mean (pooled balanced accuracy)` |
| `metrics/permutation_importance.csv` | changed | not written when `mlp` or `tabpfn` is the best model |
| `<file>.partial-<process id>-<random part>` | new, temporary | left by a run killed while writing; can be deleted |

### What to change when upgrading

**Table 16.** What analyses and scripts made for 1.6.0 need.

| if you | in 1.7.0 | see |
|---|---|---|
| ran an analysis with `quarto render analysis/tabflux.qmd` | run the wrapper with one level in `dataset.tax_level` | [How a run flows](../workflow/structure.md#how-a-run-flows) |
| rendered a report again | set `TABFLUX_RUN_DIR` (Table 2); the HTML is `analysis/tabflux.html` | [Rebuild the report](../getting-started/interactive.md#rebuild-the-report) |
| changed the notebook's code | move the change into the matching step file; never give a 1.6.0 notebook to the wrapper as report template (it would run the analysis again) | [Step by step](../getting-started/interactive.md) |
| have 1.6.0 run folders | start new ones (`dataset.version`): no `report_parts/` to show, and a rerun stops on folds made for other samples | [Reruns](../troubleshooting.md#caching-and-reruns) |
| compare with 1.6.0 numbers | rerun both sides with 1.7.0 | [Random numbers](../workflow/learners.md#random-numbers) |
| used a setting or input of Table 10 or Table 7 | rerun; in place of `blsmote`, use `smote`, `adasyn` or `balance` | [Balancing](../workflow/data-preparation.md#class-balancing) |
| wrote `dataset.id` or `dataset.version` unquoted, or with a slash or space | quote them, with letters, digits, `.`, `_` and `-` only; anything else stops the run | [`dataset`](../reference/configuration.md#dataset) |
| wrote on/off settings in quotes (`"true"`) | check the results: now read as written | [Configuration](../reference/configuration.md) |
| set TabPFN's Python or version in `.Renviron` (`TABPFN_*`) | `runtime.tabpfn` in the config now wins | [TabPFN weights](../getting-started/installation.md#tabpfn-weights) |
| read output files with your own scripts | check Table 15 | [Output files](../reference/output.md) |
| run `num_threads: auto` under a CPU limit | fewer workers and threads now; to repeat a run elsewhere, set `num_threads` and `num_jobs` to numbers | [Parallelism](../workflow/learners.md#parallelism) |

### Known limits

**Table 17.** Limits of 1.6.0 that remain; the linked sections give the messages and
what to do.

| limit | see |
|---|---|
| ADASYN stops (`missing value where TRUE/FALSE needed`) when no sample of the smaller class has one of the other class among its K nearest neighbours | [Balancing](../workflow/data-preparation.md#class-balancing) |
| xgboost and mlp with ADASYN are likely to stop during tuning in a grouped run whose fold keeps one sample of a class: the early-stopping rows, drawn as whole groups, can take it | [Grouped designs](../troubleshooting.md#grouped-designs) |
| glmnet with fast tuning stops, without the Table 6 warning, on a class with 10 or fewer samples in a training part | [Grouped designs](../troubleshooting.md#grouped-designs) |
| feature selection on 10 training samples or fewer needs 5 groups, or, without groups, a largest class of 5 samples; 1.7.0 stops and says what is needed | [Grouped designs](../troubleshooting.md#grouped-designs) |

## References

1. Antonielli L (2026). MetaFlux: a unified short-read multi-marker amplicon and shotgun
   taxonomic profiling workflow, v2.7.0. Zenodo.
   <https://doi.org/10.5281/zenodo.24714663>
2. Antonielli L, Pucher L (2026). TabFlux: machine-learning classification of microbial
   community profiles (v1.6.0). Zenodo. <https://doi.org/10.5281/zenodo.23041258> — the
   version compared here; its documentation, with the 1.6.0 case-study numbers:
   <https://github.com/iLivius/TabFlux/tree/v1.6.0/docs>
3. Carlino N, Blanco-Míguez A, Punčochář M, et al. (2024). Unexplored microbial diversity
   from 2,500 food metagenomes and links with the human microbiome. *Cell*
   187(20):5775–5795. <https://doi.org/10.1016/j.cell.2024.07.039>
4. Hossain Z, Hubbard M, Gan Y, Bainard LD (2021). Root rot alters the root-associated
   microbiome of field pea in commercial crop production systems. *Plant and Soil*
   460:593–607. <https://doi.org/10.1007/s11104-020-04779-8>
5. TabFlux CHANGELOG, sections 1.8.0 and 1.7.0.
   <https://github.com/iLivius/TabFlux/blob/main/CHANGELOG.md>
