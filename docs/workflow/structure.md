# Code structure

## The pipeline at a glance

```text
 input/                        config.yaml
 ├─ counts.csv.gz        ───┐      │
 ├─ taxa.csv.gz          ───┼──────┘
 └─ meta.csv             ───┘
            │
            ▼
 [1] Import + aggregate        counts summed to phylum … species, or kept as
     (step 05)                 sequence-hashed ASV ids / SGBs        → feature_name_map.csv
            │
            ▼
 [2] Normalise (per sample)    relative abundance → log10, fixed pseudocount
     (step 08)                 full feature space saved             → normalization.json,
                                                                      reference_features.csv
            │
            ▼
 [3] Outer folds               grouped by dataset.group; inside every fold (nested):
     (steps 09 and 14)
     ├─ feature selection      information-gain filter → recursive elimination
     ├─ tuning                 grid, Hyperband or random search per learner, two measures
     └─ fit + score            on the held-out fold                → metrics/fold_metrics.csv,
                                                                      lodo_metrics.csv,
                                                                      oof_predictions.csv
            │
            ▼
 [4] Final models              fitted before the outer folds run; the same selection + tuning, once, on all
     (steps 11 and 13)         training data                        → <method>_tuned_learner.rds
            │
            ▼
 [5] Test sets                 internal (test_split) and external (input.test_*):
     (steps 15 and 18)         align → normalise → predict → score  → metrics/*test*.csv
            │
            ▼
 [6] Importance                SHAP on the best final model         → metrics/shap_*.csv
     (step 19)
            │
            ▼
 [7] Report                    Quarto lays out what every step      → tabflux_<version>_<level>.html
     (analysis/tabflux.qmd)    printed and drew (report_parts/)
```

`scripts/run_multi_tax_levels.R` runs [1]–[7] once per level listed in
`dataset.tax_level` and stacks the metrics into
`<date>_<id>_<version>_multi_tax_results/`. The box numbers are not step numbers: the
line under each box names the steps behind it (for [7], the report template), and the
table in [The 19 steps](#the-19-steps) lists all 19.

## Repository layout

Entries marked `●` are also copied into the container image, under `/work`; the rest
stay in the repository.

```text
.
├── analysis/tabflux.qmd           ●  # the report template: lays out a finished run, computes nothing
├── config.yaml                    ●  # template configuration for your own data
├── config_cfmd_demo.yaml          ●  # the container default: an 18-dataset, 891-sample slice of the category run
├── config_cfmd_category.yaml      ●  # the public multi-class run: food category, grouped CV
├── config_metaflux_demo.yaml      ●  # the amplicon demo: healthy vs diseased field pea; tables in tests/data/
├── R/                             ●
│   ├── tabflux_config_helpers.R      # reads config.yaml, fills defaults, translates renamed keys
│   ├── tabflux_data_helpers.R        # aggregation, sequence-hashed ids, normalisation, alignment
│   ├── tabflux_cfmd_helpers.R        # a public cFMD release -> the three input files
│   ├── tabflux_selection_helpers.R   # feature selection on a training task
│   ├── tabflux_training_helpers.R    # learners, search spaces, tuners, the selection rule
│   ├── tabflux_evaluation_helpers.R  # test split, outer folds, the nested outer loop
│   ├── tabflux_scoring_helpers.R     # metric tables from mlr3 predictions, per-group tables
│   ├── tabflux_prediction_helpers.R  # pooled predictions, bootstrap intervals, curves, dumbbells
│   ├── tabflux_summary_helpers.R     # the group × rank table and figure of the wrapper
│   ├── tabflux_figure_helpers.R      # PNG + SVG copies of the report figures; the per-class SHAP figure
│   └── tabflux_runner_helpers.R      # runs the steps, keeps what they print and draw, lays it out in the report
├── scripts/                       ●
│   ├── run_multi_tax_levels.R        # the entry point: per level, the steps, then the report; stacks the metrics
│   ├── tabflux_run_level.R           # the step runner: runs the 19 steps of one taxonomic level in one R process
│   ├── steps/                        # the analysis: 01_project_setup.R … 19_feature_importance.R
│   └── make_cfmd_comparison.R        # the learner-comparison tables and figures, from a run folder
├── tests/                         ●  # plain-script tests: Rscript tests/test_<name>.R; CI runs them in the image
├── conda/                         ●  # workstation environments; the image build uses install_r_packages.R and python_constraints.txt
├── README.md, CHANGELOG.md, CITATION.cff, LICENSE, NOTICE ●  # overview, releases, citation, licence
├── Dockerfile                        # the image: R 4.5 + Python + TabPFN, GPU-ready
├── .Renviron.example                 # TabPFN and token variables, to copy into ~/.Renviron
├── .gitignore, .dockerignore         # what git and the image build leave out
├── .github/workflows/                # CI (image build, unit tests, cFMD smoke test) and the docs deploy
├── .devcontainer/                    # VS Code / Positron: the editor inside the image (docs: Step by step)
├── assets/logo.svg                   # the README logo
├── docs/, mkdocs.yml                 # this site
└── input/                            # where your three files go; only README.md ships
```

### The two cFMD configurations

Six keys differ (table below). Everything else is the same: `tax_level: SGB`,
`group: dataset`, `outer: cv`, nested, `min_samples_per_dataset: 10`,
`min_samples_per_class: 50`, `smote: none`, `calibration: none`,
`prior_correction: true`, and TabPFN's SHAP settings (25 draws, 100 rows).

| key | `config_cfmd_demo.yaml` | `config_cfmd_category.yaml` |
|---|---|---|
| `methods.pick` | `tabpfn`, `ranger` | `tabpfn`, `ranger`, `xgboost` |
| `input.cfmd.datasets` | 18 listed datasets | `[]`, every dataset |
| `evaluation.outer_folds` | 3 | 5 |
| `importance.shap_max_rows` | 100 | 300 |
| `execution.future_globals_max_gb` | 2 | 4 |
| `dataset.version` | `demo` | `category` |

- The result: 891 samples in 4 categories, about 26 min; against 3,680 samples in 7
  categories, about 52 min, on the workstation described in
  [running it](../cfmd/running.md).
- `shap_max_rows` applies when the best learner is not TabPFN. For TabPFN both use
  `tabpfn_shap_max_rows: 100`.
- `future_globals_max_gb` caps the data sent to each parallel worker.

## The 19 steps

The analysis is 19 R scripts in `scripts/steps/`, run in this order. Each file opens
with a header that says what the step takes in, what it does, what it produces, and
which steps must run before it when you
[run it by hand](../getting-started/interactive.md). Below the header is the code of
the matching chunk of the former notebook (`analysis/tabflux.qmd`, before it became the
report template), unchanged apart from a few reworded messages and comments and the
lines changed by later fixes and changes (steps 02, 03, 09, 10, 13 to 15 and 17 to 19);
the header says which. Each report section shows what its step printed and drew.

| step file | report section | what it does |
|---|---|---|
| `01_project_setup.R` | Project Setup | finds the project root, the folder with `config.yaml`, `R/` and `input/`; steps 02 and 03 build their paths from it |
| `02_methods_and_libraries.R` | Methods and Libraries | reads the config, keeps the learners named in `methods.pick`, loads the R packages and the helpers in `R/`; for TabPFN, connects R to its Python |
| `03_set_parameters.R` | Set Parameters | turns every config value into a validated R variable; sets the seed; names and creates the run folder; for cFMD input, downloads the release (or reuses it) and builds the three input files |
| `04_report_title.R` | the title block at the top (no heading of its own; in the report template it sits under Set Parameters) | the report's title, subtitle and author line, from the config |
| `05_import_data.R` | Import Data | reads the input files, sums the counts to the requested level (or names ASVs by a hash of their sequence), saves the name map |
| `06_preprocess_data.R` | Preprocess Data | drops samples without reads at this level and classes that are too small; optional subsampling for quick test runs; fixes the metrics and the positive class; prints the class sizes and, with a grouping column, a group × class table |
| `07_inspect_data.R` | Inspect Data | ordination of the samples (PCA and t-SNE): do the classes separate at all? Feeds no model |
| `08_normalize_abundances.R` | Normalize Abundances | corrects each sample for sequencing depth (default: log10 relative abundance); prints the spread of reads per sample, overall and per group; saves the settings |
| `09_define_task.R` | Define Task | builds the mlr3 task, reserves the internal test set, draws the outer folds |
| `10_prepare_modeling_inputs.R` | Prepare Modeling Inputs | the preprocessing every learner sits behind (filters, scaling, class balancing), refitted inside every fold |
| `11_feature_selection.R` | Feature Selection | optional: a small set of taxa for the final models, chosen on all training samples |
| `12_inspect_selected_taxa.R` | Inspect Selected Taxa | only with feature selection: the Inspect Data ordination on the selected taxa; feeds no model |
| `13_train_models.R` | Train models | tuning and refit of the final models, saved as `.rds` and reused by a rerun |
| `14_benchmark.R` | Benchmark | the outer loop, with selection and tuning repeated inside every fold (nested, the default); per-fold metrics and, with a grouping column, per-group metrics; picks the best learner |
| `15_prediction.R` | Prediction | the internal test set, scored by the final models; skipped without a test set |
| `16_performance_comparison.R` | Performance Comparison | benchmark and internal test scores side by side; skipped without a test set |
| `17_save_metrics.R` | Save Metrics | the metric tables in `metrics/`; the long one is what the wrapper stacks |
| `18_external_test.R` | External Test Set | your independent samples, predicted and scored; skipped when none are configured |
| `19_feature_importance.R` | Feature Importance | SHAP (the default) or permutation importance on the best final model, as `importance.method` says (`perm` gives SHAP for `mlp` and `tabpfn`) |

## How a run flows

For every taxonomic level in `dataset.tax_level`, the wrapper,
`scripts/run_multi_tax_levels.R`, writes a one-level temporary configuration and runs
the level in two parts, one after the other. Both parts together are the level's child
run; the second part alone is its child render.

1. **The steps.** The wrapper starts `scripts/tabflux_run_level.R`, the step runner. It
   runs the 19 step files one after another in one R process, so each step finds what
   the earlier ones made. The steps read the one-level configuration named in
   `TABFLUX_CONFIG`. What each step prints and draws is saved in
   `<run folder>/report_parts/<step>/`. The wrapper also names the run folder it
   expects in `TABFLUX_RUN_DIR`; if step 03 makes a different one, the step runner
   stops.
2. **The report.** Only when every step ran, Quarto renders the report template,
   `analysis/tabflux.qmd`, which reads the run folder named in `TABFLUX_RUN_DIR`. It
   computes nothing: each section lays out the output its step saved. The HTML report
   then moves to the output folder, next to the run folder.

The wrapper passes both parts their settings through four environment variables, listed
under [Environment variables](../reference/configuration.md#environment-variables).

The wrapper stops at the first level that fails. When the steps stopped, it says:

```text
Child run failed for taxonomic level '<level>': the step runner stopped with status <n>.
Its last lines above say why and, when the failed step's output was saved, where.
```

Those last lines are the step runner's. For a failed step they read
`Step <step> failed: <message>` and, if the step failed after step 03 had made the run
folder, `Its output is in <run folder>/report_parts/<step>/output.txt`. No report is
made for that level. When every step ran but Quarto could not build the report, the
wrapper says, below Quarto's own error:

```text
Child render failed for taxonomic level '<level>'.
```

In that case every step's output is saved, so the report can be
[rebuilt without computing](../getting-started/interactive.md#rebuild-the-report).
[Troubleshooting](../troubleshooting.md#a-taxonomic-level-stops) goes through both
messages. Only when every level has run does the wrapper stack the per-level metrics and
draw the group × rank figure.

Both arguments are optional; the first is the configuration file, the second the
report template:

```bash
Rscript scripts/run_multi_tax_levels.R [config.yaml] [analysis/tabflux.qmd]
```

The report template only shows what the steps saved. Do not pass a notebook from
TabFlux 1.6.0 or earlier as the second argument: it computes, so it would run the whole
analysis a second time.

**How the report stays the same.** The report's text boxes and figures come from the
`cat()` and `print()` calls in the step code. The step runner records them the way
knitr, the package Quarto runs R code with, records a chunk's output, and the report
template lays out each step's output as Quarto lays out a chunk's output. Two tests
guard this. `tests/test_runner_helpers.R` checks the step runner's rules on toy steps.
`tests/test_runner_fidelity.R` renders the same toy code once as notebook chunks and
once through the step runner and the report template, and requires the two HTML files
to be identical byte for byte. It needs Quarto and the TabPFN Python named in
`TABPFN_PYTHON`, as the image has them; when one of them is missing, it prints `SKIP`
and passes. CI builds the image and runs every test inside it before any image is
published, and there a missing Quarto or TabPFN Python makes the fidelity test fail
instead of skipping.

Every child run writes one run folder (step 03 creates it),
`<date>_<id>_<version>_target_<target>_tax_<level>_saved_learners/`, in the project root
or under `output.dir` when set, which is created when missing (in the container set it
to `/work/out`, as the shipped configs other than the template do). The HTML report is
titled from `output.report_title`, or "Predicting `<target>` from `<level>`-level
profiles" when that is empty; the run label goes in the subtitle.
[Output files](../reference/output.md) lists what the folder holds, `report_parts/`
included.
