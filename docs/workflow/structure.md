# Code structure

**What this page covers.** How the TabFlux code is organised and how one run moves
through it: the wrapper runs one analysis per taxonomic level, the step runner runs the
19 step files of a level, and the report template lays out their saved output as the
HTML report. It also maps the repository and says which step calls which helper file.

**The problem.** A classification run is a chain of dependent parts, from reading the
counts to explaining the final model. The order decides whether a score can be trusted:
taxa selection and tuning must not see the samples that score them
([Varma and Simon 2006](https://doi.org/10.1186/1471-2105-7-91)). The last steps run
after most of the computing, so a failure there has to name its step without losing the
work before it.

**How TabFlux handles it.** The step runner runs 19 step files in a fixed order, in one
R process per taxonomic level; each file's header says what the step takes in, what it
produces and which steps must run first ([The 19 steps](#the-19-steps)). What every step
prints and draws is saved in the run folder, so a failure names its step and keeps its
log, and the report is built from that output without computing
([How a run flows](#how-a-run-flows)); a test checks that this gives the same HTML as
notebook chunks ([How the report stays the same](#how-the-report-stays-the-same)). How
this differs from the single notebook of 1.6.0 is on
[What's new in 1.7.0](../about/whats-new.md#how-a-run-is-executed).

## The pipeline at a glance

The [home page](../index.md#what-a-run-does) draws a run as a metro map with eight
numbered areas. TabFlux is built on mlr3, an R machine-learning framework
([Lang et al. 2019](https://doi.org/10.21105/joss.01903)); an mlr3 task is the table a
learner is trained on, with the class column marked.

**Table 1.** The step files (in `scripts/steps/`) behind each area of the metro map, in
run order, with the main files they write (in the run folder unless noted; every file is
on [Output files](../reference/output.md)) and the setting, with its default, that
switches each part on.

| map area | steps | what the code does | main files written | runs when |
|---|---|---|---|---|
| set-up (not on the map) | 01–04 | project folder; config, input and value checks; packages, helpers and TabPFN's Python; seed; run folder; report title (Table 4) | the run folder; `input_record.csv` | always |
| 1 Input | 03, 05 | cFMD input: download a release or reuse the cache, write the three input files (03); read the input tables (05) | the cFMD cache in `input.cfmd.cache_dir` | download only with `input.source: cfmd` |
| 2 Prepare | 05–09 | aggregate to the level (05); drop empty samples, small classes and taxa without reads (06); PCA and t-SNE, for viewing only (07); depth normalisation (08); mlr3 task, internal test set, outer folds, checks that stop designs that cannot work (09) | `feature_name_map.csv`, `normalization.json`, `reference_features.csv` | always; internal test set only with `evaluation.test_split` above 0 (default 0) |
| 5 Final model · once | 10–13 | preprocessing graph in front of each learner (10); taxa selection on all training samples (11) and the ordination redrawn on them (12); tuning and refit of each picked learner (13) | `<method>_tuned_instance.rds`, `<method>_tuned_learner.rds`, `timings.csv`, `metrics/selected_features.csv` | always; 11–12 with `preprocessing.selecting` (default true) |
| 3 Estimate · every outer fold | 14 | in each outer fold, select taxa and tune again on its training part, then score its test part | `outer_fold_NN/` | always; selection and tuning repeated with `evaluation.nested` (default true), otherwise each fold refits the final models' taxa and settings |
| 4 Estimate · across folds | 14 | per-fold and per-group scores, pooled out-of-fold predictions and scores, the best learner, Platt calibration | in `metrics/`: `fold_metrics.csv`, `lodo_metrics.csv`, `oof_predictions.csv`, `oof_metrics.csv`, `benchmark_metrics_spread.csv`, `final_features.csv`; `calibration.json` (run folder) | always; `lodo_metrics.csv` with `dataset.group`; `calibration.json` with `preprocessing.calibration: platt` (default) on a two-class target |
| 6 Predict & explain | 15, 16, 18, 19 | score the internal test set beside the estimate (15–16); align, predict and score the external test set (18); SHAP or permutation importance on the best final model (19) | `metrics/test_*.csv`; `metrics/external_*.csv`; `metrics/shap_*.csv` or `metrics/permutation_importance.csv` | 15–16 with `evaluation.test_split` above 0; 18 with `input.test_counts_path` set; 19 unless `importance.method: none` or the level is left out of a non-empty `importance.levels` |
| 7 Report | 17, then the report template | save the metric tables (17); Quarto lays out `report_parts/` | in `metrics/`: `benchmark_metrics.csv`, `performance_metrics_long.csv`, `_wide.csv`, `performance_metrics.rds`; `tabflux_<version>_<level>.html` next to the run folder | always; the HTML only when all 19 steps ran |
| 8 Across levels | wrapper | stack every level's metric tables | `<date>_<id>_<version>_multi_tax_results/` | always; the group × rank table and figure only with `dataset.group` |

`<id>` and `<version>` in a name are `dataset.id` and `dataset.version`. Area 5 comes
before areas 3 and 4: step 13 fits the final models before step 14 runs the outer folds,
and each outer fold fits its own, so the estimate never scores the final models. The
wrapper runs areas 1 to 7 once per level listed in `dataset.tax_level`, then area 8 once.
Details: [From table to features](data-preparation.md),
[Learners and tuning](learners.md#tuning), [Evaluation design](evaluation.md#3-nested-or-not),
[Explaining a model](importance.md).

## Repository layout

Entries marked `●` are also copied into the container image, under `/work`.

```text
.
├── analysis/tabflux.qmd           ●  # the report template: lays out a finished run, computes nothing
├── config.yaml                    ●  # template configuration for your own data
├── config_cfmd_demo.yaml          ●  # the container default: an 18-dataset, 891-sample slice of the category run
├── config_cfmd_category.yaml      ●  # the public multi-class run: food category, grouped CV
├── config_metaflux_demo.yaml      ●  # the amplicon demo: healthy vs diseased field pea; tables in tests/data/
├── R/                             ●  # 12 helper files: the functions the steps and the wrapper call (Table 2)
├── scripts/                       ●
│   ├── run_multi_tax_levels.R        # the wrapper: per level, the steps, then the report; stacks the metrics
│   ├── tabflux_run_level.R           # the step runner: the 19 steps of one taxonomic level in one R process
│   ├── steps/                        # the analysis: 01_project_setup.R … 19_feature_importance.R
│   └── make_cfmd_comparison.R        # the learner-comparison tables and figures, from a run folder
├── tests/                         ●  # 14 plain-script tests: Rscript tests/test_<name>.R; CI runs them in the image
│   └── data/metaflux_PRJNA562911/    # the amplicon demo's input tables
├── conda/                         ●  # workstation environments; the image build uses install_r_packages.R and python_constraints.txt
├── README.md, CHANGELOG.md, CITATION.cff, LICENSE, NOTICE ●  # overview, releases, citation, licence
├── Dockerfile                        # the image: R 4.5 + Python + TabPFN + Quarto, GPU-ready
├── .Renviron.example                 # TabPFN and token variables, to copy into ~/.Renviron
├── .gitignore, .dockerignore         # what git and the image build leave out
├── .github/workflows/                # CI (image build, unit tests, cFMD smoke test; publishes the image on version tags), the tests of tools/, and the docs deploy
├── AGENTS.md, CLAUDE.md, .claude/    # instructions for Claude Code: set up, start and follow a run on the conda route
├── tools/                            # the Python scripts those instructions use, with their tests in tools/tests/
├── .devcontainer/                    # VS Code / Positron: the editor inside the image (docs: Step by step)
├── assets/logo.svg                   # the README logo
├── docs/, mkdocs.yml                 # this site
└── input/                            # your input files; only input/README.md is tracked in git, the image has an empty /work/input
```

Thirteen of the 14 test files cover the helper files (Table 2); `tests/test_preprocess_steps.R`
runs step files 06 and 08 on toy tables.

**Table 2.** The twelve helper files in `R/`: what each holds, which steps call it, and
which test in `tests/` covers it. Step 02 loads every helper file except the last two: the
step runner and the report template load the runner's, the wrapper its own.

| file | what it holds | called from | tested by |
|---|---|---|---|
| `tabflux_config_helpers.R` | reads `config.yaml`, fills defaults, translates renamed keys; report notes and warnings; writes files under a temporary name, then renames them; the input record a rerun is compared with | step 02 (most steps use its note, warning and file functions), step 03, the wrapper, the step runner | `test_config_helpers.R` |
| `tabflux_cfmd_helpers.R` | a public cFMD release turned into the three input files | step 03 | `test_cfmd_helpers.R` |
| `tabflux_data_helpers.R` | ASV IDs from sequences, aggregation to a rank, depth normalisation, alignment of new data | steps 05, 08, 18; the wrapper (rank check) | `test_data_helpers.R` |
| `tabflux_selection_helpers.R` | feature selection: the information-gain prefilter, random-forest ranking, subset sizes, one-SE rule; the ensemble mode | step 11; step 14 in every nested outer fold | `test_selection_helpers.R` |
| `tabflux_training_helpers.R` | learners, search spaces, tuners, the rule that picks one setting, the majority-class stand-in | steps 02, 09, 10, 13, 14, 15, 18, 19 | `test_training_helpers.R`, `test_all_learners.R` |
| `tabflux_evaluation_helpers.R` | internal test split, outer and inner folds, the design checks, the nested outer loop | steps 09, 10, 14 | `test_evaluation_helpers.R` |
| `tabflux_scoring_helpers.R` | metric tables from predictions, per-group tables | steps 14, 18; the prediction helpers | `test_prediction_helpers.R` (no test file of its own) |
| `tabflux_prediction_helpers.R` | pooled predictions, bootstrap intervals, ROC and calibration curves, dumbbell plots; the functions the worker processes of step 19 call | steps 14, 15, 16, 18, 19 | `test_prediction_helpers.R` |
| `tabflux_figure_helpers.R` | PNG and SVG copies of the report figures; the per-class SHAP figure; the ordination plots | steps 03 (ordination settings), 07, 12, 14, 15, 19 | `test_figure_helpers.R` |
| `tabflux_summary_helpers.R` | the wrapper's group × rank table and figure; the chance line and fold labels of step 14's per-group figure | the wrapper; step 14 | `test_summary_helpers.R` |
| `tabflux_runner_helpers.R` | runs the steps, records what they print and draw, lays it out in the report | the step runner, the report template | `test_runner_helpers.R`, `test_runner_fidelity.R` |
| `tabflux_wrapper_helpers.R` | how a run ended: Ctrl+C or a failure, the failed step and its log, the outcome file; what `--check` copies from an earlier run | the wrapper | `test_wrapper_helpers.R`, `test_summary_helpers.R` |

## The 19 steps

The analysis is 19 R scripts in `scripts/steps/`, run in the order of Table 4. Every
step file opens with a header in the same parts (Table 3), so a step can be read, and
[run by hand](../getting-started/interactive.md), on its own. The code under the header
is the 1.6.0 notebook chunk named under *Former notebook chunk*, changed only in
messages, comments and the lines later fixes changed (listed in `CHANGELOG.md`,
summarised on [What's new in 1.7.0](../about/whats-new.md#new-in-170)).

**Table 3.** The parts of a step file's header, in order.

| part | what it says |
|---|---|
| Why this step | the problem the step solves, in biological or statistical terms, and where it sits between its neighbours |
| Takes in | one line per source step: the objects it needs from that step, the settings, and the files it reads |
| What it does | the actions, numbered in code order |
| Produces | the objects and files it makes, each with the step that uses it next, and what the report shows |
| Random numbers | only in the steps that draw any (12 of 19): what is drawn and from which seed |
| Run by hand | the steps that must run first, in the same R session |
| Former notebook chunk | the chunk of the 1.6.0 notebook the code came from |

**Table 4.** The 19 step files in run order, the report section that shows what each
printed and drew, and what the step does.

| step file | report section | what it does |
|---|---|---|
| `01_project_setup.R` | Project Setup | finds the project root, the folder with `config.yaml`, `R/` and `input/`; steps 02 and 03 build their paths from it |
| `02_methods_and_libraries.R` | Methods and Libraries | reads the config, keeps the learners in `methods.pick`, loads the R packages and the helpers (all but the runner's); for TabPFN, connects R to its Python |
| `03_set_parameters.R` | Set Parameters | checks every config value (stops on one out of range) and that the input files exist; sets the seed; creates the run folder and checks it can be written; for cFMD input, downloads or reuses the release and builds the three input files; writes `input_record.csv`; on a rerun, stops when the input or the data settings differ |
| `04_report_title.R` | the title block (no heading of its own; in the report template under Set Parameters) | title, subtitle and author line from the config; without `output.report_title` the title is "Predicting `<target>` from `<level>`-level profiles", `<level>` written ASV, SGB or as the rank name |
| `05_import_data.R` | Import Data | reads the input files, sums the counts to the level (or names ASVs by a hash of their sequence), saves the name map |
| `06_preprocess_data.R` | Preprocess Data | drops samples without reads and too-small classes, naming them; optional subsampling; drops taxa without reads in the kept samples; applies `feat_to_keep`; fixes the metrics, checks the positive class; prints the class sizes and, with a grouping column, a group × class table |
| `07_inspect_data.R` | Inspect Data | PCA and t-SNE of the samples: do the classes separate at all? Feeds no model |
| `08_normalize_abundances.R` | Normalize Abundances | corrects each sample for sequencing depth (default: log10 relative abundance); prints the method, the pseudocount of the log methods, and the spread of reads per sample, overall and per group (cFMD input: the totals in per cent); saves the settings |
| `09_define_task.R` | Define Task | builds the mlr3 task, reserves the internal test set, draws the outer folds; stops designs that cannot work (for example an empty internal test set, training data with a single group, more workers than the machine allows); warns about folds that lack a class and notes samples no outer fold tests |
| `10_prepare_modeling_inputs.R` | Prepare Modeling Inputs | the preprocessing every learner sits behind (filters, scaling, class balancing), refitted inside every fold; stops a grouped design whose tuning would stop for certain |
| `11_feature_selection.R` | Feature Selection | on by default (`preprocessing.selecting`): a small set of taxa for the final models, chosen on all training samples |
| `12_inspect_selected_taxa.R` | Inspect Selected Taxa | only with feature selection: the Inspect Data ordination on the selected taxa; feeds no model |
| `13_train_models.R` | Train models | tuning and refit of the final models, saved as `.rds` and reused by a rerun |
| `14_benchmark.R` | Benchmark | the outer loop, with selection and tuning repeated in every fold (nested, the default); per-fold, pooled out-of-fold and, with a grouping column, per-group metrics; the taxa each final model saw; picks the best learner |
| `15_prediction.R` | Prediction | the internal test set, scored by the final models; skipped without a test set |
| `16_performance_comparison.R` | Performance Comparison | benchmark and internal test scores side by side; skipped without a test set |
| `17_save_metrics.R` | Save Metrics | the metric tables in `metrics/`; the wrapper stacks the long one |
| `18_external_test.R` | External Test Set | your independent samples, predicted and scored; skipped when none are configured |
| `19_feature_importance.R` | Feature Importance | SHAP (the default) or permutation importance on the best final model, as `importance.method` says (`perm` gives SHAP for `mlp` and `tabpfn`) |

## How a run flows

<figure markdown="span">
  ![Diagram of one level of a run: the wrapper on top; a one-level config, the child run with 19 step squares writing into report_parts, and the child render building the report; two red failure boxes; the multi-level folder at the bottom.](../assets/diagrams/run-organisation.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. One taxonomic level of a run. For each level in <code>dataset.tax_level</code> the wrapper (blue) writes a one-level config and starts two child processes. The child run (teal) runs steps 01 to 19 in one R process and saves what each step printed and drew under <code>report_parts/&lt;step&gt;/</code>; the child render (brown) starts only when all 19 steps ran and lays those parts out as the report. Red: what each failure message means and leaves on disk. Drawn from <code>scripts/run_multi_tax_levels.R</code>, <code>scripts/tabflux_run_level.R</code> and <code>R/tabflux_runner_helpers.R</code>, TabFlux 1.8.0. A level that fails gets no report, and the wrapper stops before the next level.</figcaption>
</figure>

For every level in `dataset.tax_level`, the wrapper (`scripts/run_multi_tax_levels.R`)
writes a one-level temporary configuration and runs the level in two parts, one after
the other:

1. **The steps (child run).** The step runner, `scripts/tabflux_run_level.R`, runs the
   19 step files in one R process, so each step finds what the earlier ones made. The
   steps read the one-level configuration named in `TABFLUX_CONFIG`; what they print and
   draw is saved in `<run folder>/report_parts/<step>/`. If step 03 makes another run
   folder than the one the wrapper names in `TABFLUX_RUN_DIR`, the step runner stops.
2. **The report (child render).** Only when every step ran, Quarto renders the report
   template, `analysis/tabflux.qmd`, on the run folder named in `TABFLUX_RUN_DIR`. It
   computes nothing, so a report never comes from code run out of order, a common
   reason notebooks cannot be rerun to the results they show
   ([Pimentel et al. 2019](https://doi.org/10.1109/MSR.2019.00077)). The HTML report
   then moves next to the run folder, titled as the step 04 row of Table 4 says.

The wrapper passes its settings through five environment variables
([Environment variables](../reference/configuration.md#environment-variables)); the step
runner takes no command-line arguments
([Run it step by step](../getting-started/interactive.md)). For a level left out of a
non-empty `importance.levels`, the wrapper runs step 19 with `importance.method: none`,
so the step only prints a skip note
([Configuration](../reference/configuration.md#importance)).

Before the first level, the wrapper checks that every rank in `dataset.tax_level` names
at least one feature (input from files only; ASV and SGB need no check), that it can
write into `output.dir` and into the folders an earlier run left there, and, in the
container, that `output.dir` does not start with `~`. It claims each run folder with a
lock, so a second run into the same folder stops before step 01, and it says when it
will replace an earlier report or cross-level tables.

With `--check` it makes the same checks, then runs only steps 01 to 10 of each level, all
that comes before the first model. The steps write into a temporary folder, which gets
copies of the settings and tunings an earlier run saved in the run folder, so a rerun that
would stop on them stops here too. A check claims no lock and changes nothing in
`output.dir`, with one exception: cFMD input goes into its cache, `input.cfmd.cache_dir`, as
in a run, and both shipped cFMD configs have that folder in `output.dir`
([Running on your own data](../getting-started/quick-start.md#running-on-your-own-data)).

The wrapper stops at the first level that fails, and that level gets no report:

- a failed step: the step runner names the step and, if step 03 had already made the
  run folder, where that step's output was saved; the wrapper stops with a failed child
  run;
- a run stopped from outside, by the system when memory runs out or by you with Ctrl+C: a
  message of its own;
- a failed Quarto build after all steps ran: the wrapper stops with a failed child
  render; every step's output is kept, so the report can be
  [rebuilt without computing](../getting-started/interactive.md#rebuild-the-report).

[Troubleshooting](../troubleshooting.md#a-taxonomic-level-stops) quotes the messages
with causes and fixes. When every level has run, the wrapper stacks the per-level metric
tables and, with a grouping column, writes the group × rank table and figure. Whichever way
the run ended, it then adds a row to `logs/run_outcome.tsv` in `output.dir`: the time, the
outcome and, after a failure, the step and its log
([The outcome file](../reference/output.md#the-outcome-file)).

Each child run writes one run folder, made by step 03, in `output.dir` (the project root
when empty; in the container set `/work/out`, as the three shipped configs do);
[Output files](../reference/output.md#the-run-folder) gives its name pattern and
contents. All arguments of the wrapper are optional, the configuration file first, the
report template second; `--check` can stand anywhere:

```bash
Rscript scripts/run_multi_tax_levels.R [config.yaml] [analysis/tabflux.qmd] [--check]
```

!!! warning "Do not pass a 1.6.0 notebook"

    A notebook from TabFlux 1.6.0 or earlier computes: as the second argument, it would
    run the whole analysis a second time.

### How the report stays the same

The report's text boxes and figures come from the `cat()` and `print()` calls in the
step code. The step runner records them as knitr (the package Quarto runs R code with)
records a chunk's output, and the report template lays them out as Quarto lays out a
chunk's output. `tests/test_runner_helpers.R` checks the step runner's rules on toy
steps. `tests/test_runner_fidelity.R` renders the same toy code once as notebook chunks
and once through the step runner and the report template, and requires the two HTML
files to be identical byte for byte. It needs Quarto and the TabPFN Python named in
`TABPFN_PYTHON`, as the image has them; without one of them it prints `SKIP` and passes,
except in CI, which runs every test inside the image before any image is published and
counts the missing tool as a failure.

## References

1. Lang M, Binder M, Richter J, et al. (2019). mlr3: a modern object-oriented machine
   learning framework in R. *Journal of Open Source Software* 4(44):1903.
   <https://doi.org/10.21105/joss.01903>
2. Pimentel JF, Murta L, Braganholo V, Freire J (2019). A large-scale study about
   quality and reproducibility of Jupyter notebooks. *2019 IEEE/ACM 16th International
   Conference on Mining Software Repositories (MSR)*, 507–517.
   <https://doi.org/10.1109/MSR.2019.00077>
3. Varma S, Simon R (2006). Bias in error estimation when using cross-validation for
   model selection. *BMC Bioinformatics* 7:91. <https://doi.org/10.1186/1471-2105-7-91>
