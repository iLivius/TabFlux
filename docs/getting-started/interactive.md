# Run it step by step

**What this page covers.** How to run the 19 step files (`scripts/steps/`) by hand in an
editor's R console, keeping every object they make: in the TabFlux image as a VS Code dev
container, or with your own R on a workstation; then how to get the report and rebuild one
from a run folder. A normal run ([Quick start](quick-start.md)) needs none of this: the
wrapper, `scripts/run_multi_tax_levels.R`, runs every step and writes the report.

**The problem.** The wrapper runs each taxonomic level in a fresh R process that ends with the
level: only the run folder remains, not the objects you need to look inside a step, test a
change or find why a step stops. Code run by hand is easily run differently from the script
(steps out of order or twice, objects or a Python left from an earlier run, other package
versions), which can stop the run or silently change its numbers, a known reason why analyses
cannot be repeated
([Sandve et al. 2013](https://doi.org/10.1371/journal.pcbi.1003285);
[Pimentel et al. 2019](https://doi.org/10.1109/MSR.2019.00077)).

**How TabFlux handles it.** The step files are the code the wrapper runs, not a copy. A short
list of [rules](#rules-for-any-editor) keeps a run by hand equal to a scripted one: a fresh R,
one taxonomic level, the steps in order. The [dev container](#vs-code-in-the-container) runs
them on the image's pinned software ([Boettiger 2015](https://doi.org/10.1145/2723872.2723882));
the [workstation route](#rstudio-rstudio-server-positron) uses your own R. A run by hand writes
the wrapper's run folder, so the wrapper can [make the report](#render-the-report) afterwards,
reusing what the run saved.

**Table 1.** The two routes: the same steps, with R, packages and TabPFN from different places.

| | in the container (recommended) | on the workstation |
|---|---|---|
| R and packages | the image's: R 4.5.3 and pinned package versions ([What the image pins](installation.md#what-the-image-pins)) | your R with TabFlux's packages: the conda environment `tabflux-r`, or a system R for RStudio Server |
| TabPFN | in the image (Python in `/opt/venv`); the GPU when the host has one | the conda environment `tabflux-tabpfn35-gpu` |
| editor | VS Code with the repository's dev container; Positron's dev-container support is experimental (setting `dev.containers.enable`) | RStudio, RStudio Server, Positron or VS Code |
| numbers compared with a `docker run` | the same software | can differ slightly: the same package versions, compiled on your machine |

## The steps

The steps are `01_project_setup.R` to `19_feature_importance.R` in `scripts/steps/`, run in the
order of their numbers. Each opens with a header, a block of comments saying what the step
takes in, does and produces, and which steps must run before it. The report has one section
per step, in the same order (step 04 writes the title block, so it has no heading):
[the 19 steps](../workflow/structure.md#the-19-steps).

To change the analysis, edit the step files in your checkout and run them from there, by hand
or with the wrapper; a `docker run` of the image runs the copy built into it. A change made to
the TabFlux 1.6.0 notebook goes into the step file of the same number (its header names the
chunk). Never give that notebook to the wrapper as its report template: it computes, so the
analysis would run twice
([What to change when upgrading](../about/whats-new.md#what-to-change-when-upgrading)).

## By hand and scripted

**Table 2.** Steps run by hand compared with the wrapper.

| | by hand in an editor | the wrapper (step runner + report) |
|---|---|---|
| R process | the editor's; every object stays there | a fresh one per taxonomic level, ending with its steps |
| working folder | the project folder ([rule 1](#rules-for-any-editor)) | `analysis/`, for every step |
| TabFlux's notes and warnings (e.g. `Config source: …`) | R messages and warnings, in the console | printed text: in the report, the console and the step's `output.txt` |
| other messages and warnings (e.g. from R packages) | the console | the console and the step's `output.txt`, not the report (one exception below) |
| figures | the editor's plot pane or tab ([rule 6](#rules-for-any-editor)) | PNG files of 10 × 7 inches at 300 dpi in `report_parts/<step>/`, shown in the report |
| run-folder files | models, per-fold results, `metrics/`, `figures/` | the same, plus `report_parts/` |
| report | none: run the [wrapper](#with-the-wrapper) afterwards; it reuses what the run folder holds | one HTML file per taxonomic level |

The exception: with `execution.log_threshold` at `info` or `debug`, mlr3's log lines from the
worker processes (tuning, importance) also reach `output.txt` and the report, which can grow
very long; those of the main R process reach only the console.

Run by hand, R holds back the warnings of a `source()` call until the step (or the catch-up
loop of [rule 6](#rules-for-any-editor)) has finished, and above ten only counts them:
`warnings()` lists them. The environment variables a run by hand reads:
[environment variables](../reference/configuration.md#environment-variables). No step reads
`TABFLUX_RUN_DIR`; it serves only to [rebuild a report](#rebuild-the-report).

To run one level's steps from a shell, without an editor or a report:
`TABFLUX_CONFIG=<config file> Rscript scripts/tabflux_run_level.R`, from the project folder.
The step runner takes no arguments (one given stops it) and reads its config from
`TABFLUX_CONFIG` only.

## Rules for any editor

1. **Work from the project folder**, the one that holds `config.yaml`, `R/`, `input/` and
   `scripts/`. Paths on this page start there; step 01 looks for the project there.
2. **Choose the configuration first.** In the R console, before the first step:

    ```r
    Sys.setenv(TABFLUX_CONFIG = "config_cfmd_demo.yaml")
    ```

    A relative path is taken from the project folder. Without the variable, step 02 reads
    `config.yaml`, the template for your own data.

3. **One taxonomic level.** With several in `dataset.tax_level`, step 03 stops ("Multiple
   taxonomic levels detected") and points to the wrapper, which runs them one at a time.
4. **Restart R first.** Step 02 connects R to TabPFN's Python, which works only if nothing in
   this R process has started another Python. A fresh R also holds no object of an earlier run
   for a step to pick up when a step before it was skipped (step 19, for example, takes the
   final models from `learners_best` when it exists). Restart R after a run with TabPFN too:
   step 02 points `R_ENVIRON_USER` at an empty file, so an R process started later from this
   R session skips `~/.Renviron`.
5. **In order, 01 to 19, without restarting R.** Every step uses objects the steps before it
   made. Steps 06, 07 and 08 cannot be run again on their own (06 changes the table it reads,
   08 overwrites it with normalised values, 07 would draw a different t-SNE map): start again
   from step 03. Step 12, run again alone, also draws a different t-SNE map, having no seed of
   its own; start again from step 11 to redraw it as in the report.
6. **Run a whole step with `print.eval = TRUE`**, so that its figures appear:

    ```r
    source("scripts/steps/01_project_setup.R", print.eval = TRUE)
    ```

    It prints what a line leaves visible (a plot, or a value not stored in a variable), as the
    console does for a typed line; a plain `source()` skips the figures Table 3 marks. Or run
    the step file's lines one by one in the editor. To catch up after a restart, set
    `TABFLUX_CONFIG` again and run the steps before the one you want, in order:

    ```r
    # The 19 step files, in run order: list.files() sorts them by name.
    step_files <- list.files("scripts/steps", pattern = "[.]R$", full.names = TRUE)
    # Run steps 01 to 12, to continue with step 13 (Train models);
    # change 12 to the number of the last step to run.
    for (step_file in step_files[1:12]) {
      source(step_file, print.eval = TRUE)
    }
    ```

    `list.files()` takes every `.R` file in `scripts/steps/`, so a copy kept there (for
    example `14_benchmark_test.R`) shifts the `[1:12]` range: keep copies elsewhere.

7. **Check each step** against Table 4, before the long steps 13, 14 and 19.
8. **Results** go to the run folder in `output.dir` that the wrapper uses on the same day with
   the same configuration. A step run again reuses the tuned models and per-fold results saved
   there (and step 19's SHAP values, when nothing they depend on changed); to start over,
   delete the run folder or change `dataset.version`. What else a rerun reuses, and when it
   stops instead: [What a rerun reuses](../reference/output.md#what-a-rerun-reuses)
   (messages: [Caching and reruns](../troubleshooting.md#caching-and-reruns)).
9. **`analysis/tabflux.qmd` is the report template, not the analysis.** It only lays out what
   the step runner saved in a run folder; running its chunks, Preview or Render computes
   nothing, and without `TABFLUX_RUN_DIR` the render stops.

### Figures each step draws

**Table 3.** The steps that draw figures, how many (cFMD demo / amplicon demo), what they show,
and which ones a plain `source()` skips.

| step | figures | what they show | shown only with `print.eval = TRUE` | print copies in `figures/` |
|---|---:|---|---|---|
| 07 Inspect Data | 5 / 5 | scree plot; PCA by class; the taxa that shape the first components (horizontal bars); elbow plot; t-SNE by class | all five | - |
| 10 Prepare Modeling Inputs | 1 / 1 | class distribution | the class distribution | - |
| 12 Inspect Selected Taxa | 5 / 5, only with `preprocessing.selecting` | the five of step 07, for the selected taxa | none | - |
| 14 Benchmark | 5 / 7 | balanced accuracy per outer fold and learner, and per held-out group (grouped runs); performance measures (accuracy and balanced accuracy, 0–1); out-of-fold predictions right and wrong by class; prediction overview of the best learner. Two-class targets add ROC curves per fold and the calibration curve | balanced accuracy per learner, performance measures, prediction overview | `per_group_balanced_accuracy` (grouped runs), `out_of_fold_by_class`, `calibration_curve` (two classes) |
| 15 Prediction, 16 Performance Comparison | 0 / 0: only with `evaluation.test_split` above 0 | 15: internal test predictions right and wrong by class; 16: each benchmark score beside its internal test score, in two layouts | none | `internal_test_by_class` (step 15) |
| 18 External Test Set | 0 / 0: only with an external test set | each benchmark score beside its external test score, in two layouts; with `input.test_group`, balanced accuracy per group; two-class targets add each sample's probability of the positive class | none | - |
| 19 Feature Importance | 2 / 2 with SHAP (1 with `perm`, none with `none`) | the taxon ranking, and with SHAP its split by class | none | `importance_<method>`, `importance_by_class` |

"None" in the `print.eval` column: those figures are printed inside a block or by
`show_and_save_figure()` and always appear. The `figures/` copies (PNG at 300 dpi and SVG) are
written on both routes.

- **Steps 07 and 12.** The top taxa cover the components up to 90 % of the variance, at most
  10, labelled as in the importance figures (at ASV level, the ID with its taxonomy). Samples
  with no reads in the plotted taxa are left out of the PCA and t-SNE plots, with a note; the
  models still use them (cFMD demo: 16 samples in step 07). Step 12 filters taxa by
  prevalence, and so can leave samples out, only with `preprocessing.normalization: "none"`.
- **Step 14, ROC.** Grey lines only for folds with both classes; the subtitle says how many
  (`N of M outer folds hold both classes and have a curve`), and each panel title gives the
  learner's pooled out-of-fold AUC. The per-group figure of the cFMD case study:
  [Per fold](../cfmd/results.md#per-fold).

### Check each step

**Table 4.** Lines each step prints, with the cFMD demo's values in the container (cFMD
v1.3.2, SGB; TabFlux 1.7.0, one GPU), written as the console prints them (no thousands
separators).

| step | line in the console | cFMD demo | if it differs |
|---|---|---|---|
| 02 | `Config source: …` | `config_cfmd_demo.yaml`: the file in `TABFLUX_CONFIG` | `config.yaml` = `TABFLUX_CONFIG` not set: restart R and set it ([rule 2](#rules-for-any-editor)) |
| 02 | `TabPFN Python given by …` | `TABPFN_PYTHON` (the image's Python) | `Using TabPFN env: <name>` on the workstation route |
| 02 | `Python: …`, `tabpfn package: …`, `model version: …` | `3.12.3`, `9.0.0`, `ModelVersion.V3_5` | another Python = reticulate is bound elsewhere ([Table 8](#when-something-goes-wrong)) |
| 02 | `TabPFN device: …` | `GPU (1 visible)` | `CPU (…)` = TabPFN sees no GPU and runs much slower ([GPU](installation.md#gpu)) |
| 02 | `TabPFN v3.5 weights: …` | `found in the model cache; no key needed.` | `not in the model cache; …` = step 13 downloads them, or step 02 stops without a key ([TabPFN weights](installation.md#tabpfn-weights)) |
| 03 | `Input source: …` (cFMD input only) | `cFMD v1.3.2, 1020 samples x 4494 taxa from 18 datasets` | other counts = another dataset list |
| 03 | `Created new directory: …` or `Using existing directory: …` | the run folder's name | `Using existing directory` = its saved results are reused, or the run stops after a change to the input files or most data settings ([rule 8](#rules-for-any-editor)) |
| 05 | `Samples: …, features: …, feature level: …, target: …` | `1020`, `4494`, `SGB`, `category` | - |
| 06 | `Dropping … class(es) …` and `Dropping … taxa …` | 8 classes with fewer than 50 samples; 541 taxa with no reads in the 891 samples kept | other classes = check `preprocessing.min_samples_per_class` |
| 06 | `After filtering: …` and `Class distribution:` | `891 samples and 3953 features`; dairy 447, fermented_meat 154, fruits_and_vegetables 159, meat 131 | - |
| 09 | `Evaluation design: …` | `test_split = 0, outer = cv (3 folds), nested = TRUE, inner = auto` | - |

A wrapper run prints the one-level copy of the config as its config source
(`config_cfmd_demo_sgb.yaml`).

## VS Code, in the container

With the repository's development container (`.devcontainer/`), VS Code reopens the
repository inside the TabFlux image: the editor runs on your computer; R, its packages, Quarto,
TabPFN and the GPU in the container.

### What you need for the dev container

**Table 5.** What the dev container needs, and where.

| where | what |
|---|---|
| your computer | VS Code with the **Dev Containers** extension (`ms-vscode-remote.remote-containers`), installed locally; **Remote - SSH** as well when the repository is on another machine |
| the machine that holds the repository | Docker, a checkout of the repository and, for the GPU, the NVIDIA driver and NVIDIA Container Toolkit |
| once | the TabFlux image. VS Code pulls `ghcr.io/ilivius/tabflux:1.7.0`; to use an image built from the checkout instead, build it under that name first: `docker build -t ghcr.io/ilivius/tabflux:1.7.0 .` |
| once, for TabPFN-3.5 | the weights in `~/.cache/tabpfn` on the Docker machine, or the means to download them ([TabPFN-3.5 weights](#tabpfn-35-weights)) |

### Open the repository in the container

1. Repository on another machine: F1 → **Remote-SSH: Connect to Host…**, then
   **File → Open Folder** on the repository folder itself.
2. F1 → **Dev Containers: Reopen in Container**. The current window becomes the container
   window; to keep working on the host as well, do steps 1–2 in a second window
   (**File → New Window**).
3. The first time takes one to two minutes (VS Code adds a small layer to the image and
   installs the Quarto and R extensions in the container), longer if the image, several GB,
   must be downloaded first ([Downloads and disk space](installation.md#downloads-and-disk-space)).
   Later openings take seconds. The status bar then reads **Dev Container: TabFlux**.
4. Check it in a terminal (**Terminal → New Terminal**; the prompt is in `/work`):

    ```bash
    R --version | head -1    # R 4.5.3
    nvidia-smi -L            # the GPU, when the host has one
    ```

**Table 6.** Three folders inside the container are folders of the Docker machine.

| in the container | on the Docker machine |
|---|---|
| `/work` | the repository checkout; edits apply at once |
| `/work/out` | `out/` in the checkout (git-ignored): run folders, the cFMD download |
| the container user's `~/.cache/tabpfn` | `~/.cache/tabpfn`: TabPFN weights and the Prior Labs key file |

The container runs as your user, so its files in the checkout are yours.

### Run the cFMD demo

1. F1 → **R: Create R Terminal**. It opens an **R Interactive** terminal in `/work`, the
   project folder.
2. In that terminal: `Sys.setenv(TABFLUX_CONFIG = "config_cfmd_demo.yaml")`.
3. Run the steps in order, one line each ([rule 6](#rules-for-any-editor)):

    ```r
    source("scripts/steps/01_project_setup.R", print.eval = TRUE)
    source("scripts/steps/02_methods_and_libraries.R", print.eval = TRUE)
    source("scripts/steps/03_set_parameters.R", print.eval = TRUE)
    ```

    and so on, to `19_feature_importance.R`. Or open a step's file to run its lines one by
    one.

4. For the report, run the wrapper afterwards ([render the report](#render-the-report)).

Plots open in a VS Code tab; `View(x)` shows a data frame as a table. Results
go to `out/<date>_TabFlux_demo_target_category_tax_sgb_saved_learners/`. How long each part
takes: [Smaller and faster](quick-start.md#smaller-and-faster).

For the amplicon demo, set `TABFLUX_CONFIG = "config_metaflux_demo.yaml"`: its tables are in
`tests/data/metaflux_PRJNA562911/`, nothing is downloaded, and the run folder is
`out/<date>_TabFlux_metaflux_demo_target_health_tax_genus_saved_learners/`. The full cFMD run
uses `config_cfmd_category.yaml`: 3,680 samples, five folds, three learners
([what the run cost](../cfmd/results.md#what-the-run-cost)).

**Restart R**: close the R Interactive terminal (bin icon), open a new one, set
`TABFLUX_CONFIG` again and catch up with the loop in [rule 6](#rules-for-any-editor).

### Your own data

Put the three files in `input/` and edit `config.yaml` ([your own data](your-data.md)), with
one taxonomic level; `TABFLUX_CONFIG` is then not needed. Run folders go to the repository
root (git-ignored), or to `out/` with `output.dir: "/work/out"`.

### TabPFN-3.5 weights

With the weights in `~/.cache/tabpfn`, nothing is needed. The first download needs a one-time
licence acceptance on a Prior Labs account:

1. Log in (or register) at <https://platform.priorlabs.ai>, accept the TabPFN-3.5 licence
   under **Licenses** and create a key under **API Keys**. The site shows the key only
   once, when it is made, and asks when it should expire (default: 30 days).
2. On the Docker machine, store the key where the package looks for it; the container reads it
   through the mounted cache. Paste the key into the file in a text editor (in a Linux
   terminal with Ctrl+Shift+V or the right-click menu, on macOS with Cmd+V):

    ```bash
    mkdir -p ~/.cache/tabpfn
    nano ~/.cache/tabpfn/auth_token       # paste the key; save: Ctrl+O, Enter; quit: Ctrl+X
    chmod 600 ~/.cache/tabpfn/auth_token
    ```

The key file works in the dev container and on a workstation; a plain `docker run` does not
read it, so pass `-e TABPFN_TOKEN` there ([TabPFN weights](installation.md#tabpfn-weights)).
The dev container also passes `TABPFN_TOKEN`, `HF_TOKEN` (v2.5 weights) and `GITHUB_TOKEN`
from the environment VS Code was started from: export them first, then **Dev Containers:
Rebuild Container**. The Docker machine's `~/.Renviron` is not read in the container, but a
`.Renviron` in the checkout is: step 02 reads it as `/work/.Renviron`.

## RStudio, RStudio Server, Positron

Without the container, the steps run on the R the editor starts, with its packages; numbers
can differ slightly from a container run ([installation](installation.md#conda)).

### What you need without the container

- **An R with TabFlux's packages**, run by the editor:
    - the conda route of [installation](installation.md#conda) installs them into the
      `tabflux-r` environment. Start RStudio from a shell where that environment is active; in
      Positron, select its R as the interpreter; in VS Code, set the R extension's R path to
      it;
    - RStudio Server runs one R for all its users, chosen by the administrator (usually the
      system R). That R needs the packages of `conda/install_r_packages.R`; run with it, the
      script installs them there ([Conda](installation.md#conda)).
- **The TabPFN environment** from the conda route (`tabflux-tabpfn35-gpu`).
- **A configuration with workstation paths.** The cFMD configurations write to `/work/out`, a
  container path. Copy one into `input/` (git-ignored) and change three entries:

    ```bash
    cp config_cfmd_demo.yaml input/demo_workstation.yaml
    ```

    **Table 7.** The three entries to change in the copied config.

    | entry | value |
    |---|---|
    | `output.dir` | `"out"`: run folders in `out/` of the repository |
    | `input.cfmd.cache_dir` | `"out/cfmd_cache"` |
    | `runtime.tabpfn.env_name` | the TabPFN environment's full path, e.g. `"<conda root>/envs/tabflux-tabpfn35-gpu"` (`conda env list` shows it). With a bare name step 02 must find conda itself, which the R of an RStudio Server may not |

    The amplicon demo's config needs only `output.dir` and `runtime.tabpfn.env_name`: it has no
    cFMD block, and its input paths are relative to the project folder.

### Run it

1. Restart R; in VS Code, open a new R terminal.
2. Work from the project folder: in Positron and VS Code, open the repository folder itself; in
   RStudio, type `setwd("<full path of the TabFlux folder>")` in the console.
3. In the console: `Sys.setenv(TABFLUX_CONFIG = "input/demo_workstation.yaml")`.
4. Run the step files in order, 01 to 19 ([rule 6](#rules-for-any-editor)).

Step 01 looks for the project from the file open in the RStudio editor first, then from R's
working folder. If it stops with "Could not resolve the project root", set
`Sys.setenv(TABFLUX_WORKDIR = "<full path of the TabFlux folder>")` before step 01.

## Render the report

A run by hand makes no report: the report is put together from what the step runner saves in
the run folder, and a run by hand saves nothing for it. Run the wrapper (below), or
[rebuild](#rebuild-the-report) the report of an earlier wrapper run
([How a run flows](../workflow/structure.md#how-a-run-flows)).

### With the wrapper

From the project folder, in a shell where `Rscript` finds TabFlux's packages and `quarto` is on
the PATH (in the container: a new terminal, not the R terminal):

```bash
Rscript scripts/run_multi_tax_levels.R config_cfmd_demo.yaml
```

Name the configuration the steps ran with (on the workstation, for example,
`input/demo_workstation.yaml`). The wrapper runs the 19 steps again, in a fresh R process per
taxonomic level, then renders the report (for the demo, `tabflux_demo_sgb.html` in `out/`).
On the same day and with the same configuration it uses the run folder of your run by hand:
it computes steps 01 to 12 again, feature selection included, and reads back the tuning, the
final models, the outer-fold predictions and, when nothing they depend on has changed, the
SHAP values (step 19 prints `SHAP: the values of the <n> explained samples were read back from …`).
To reuse a run by hand from an earlier day, set `output.run_date` to the date in the folder's
name, for example `"2026-12-04"`. If a level stops, the console says why
([a taxonomic level stops](../troubleshooting.md#a-taxonomic-level-stops)).

### Rebuild the report

The step runner saves what each step printed and drew in the run folder's `report_parts/`, and
the report is put together from there. To build it again without computing, for example after
"Child render failed for taxonomic level …", render the report template from the project
folder with the run folder's full path in `TABFLUX_RUN_DIR`:

```bash
TABFLUX_RUN_DIR="<full path of the run folder>" quarto render analysis/tabflux.qmd
```

- The report is `analysis/tabflux.html`; copy it elsewhere to keep it, as the next rebuild
  overwrites it. It shows the day of the rebuild as its date; the run folder's name carries the
  run date.
- Give a full path: a relative one is read from `analysis/`, where Quarto starts R.
- A rebuild needs a TabFlux checkout of the version that made the run folder, R with knitr
  and rmarkdown, and Quarto: no TabPFN Python, no GPU, so it also works on another computer.
- After a failed step ("Child run failed for taxonomic level …"), a rebuild shows the steps that
  ran, the failed step with its error, and "This step has not been run yet." for the rest; the
  failed step's `report_parts/<step>/output.txt` holds its whole log. When a run stops
  before step 03 has made the run folder, the console is its only record.
- Steps run by hand write nothing to `report_parts/`: a rebuild shows the last step-runner run
  in that folder, if any. The render stops, saying why, without `TABFLUX_RUN_DIR` or when the
  folder has no `report_parts/`; the causes, and a template copy kept elsewhere:
  [Rebuilding a report](../troubleshooting.md#rebuilding-a-report).

## When something goes wrong

**Table 8.** Problems met when running the steps by hand or in the editor, and what to do.

| symptom | cause and fix |
|---|---|
| "Multiple taxonomic levels detected in 'dataset.tax_level'" | `TABFLUX_CONFIG` was not set (so `config.yaml` was read), or the configuration lists several levels; restart R, set `TABFLUX_CONFIG` or keep one level, and start again from step 01 |
| "reticulate is already initialized to '…' instead of '…'", or "reticulate bound to '…' instead of '…'" | another Python was started in this R process before step 02 (such as an earlier run with another configuration); restart R and run again from step 01 |
| `object '<name>' not found` | a step before it did not run in this R process (after a restart, or a skipped step); catch up with the loop in [rule 6](#rules-for-any-editor) |
| step 14: "`<method>`: no tuned model, neither in memory nor in …" | step 13 did not run, or a learner was added to `methods.pick` after it ran; run step 13 first ([Caching and reruns](../troubleshooting.md#caching-and-reruns)) |
| "TABFLUX_RUN_DIR is not set" or "No report_parts/ folder", from Preview, Render or `quarto render` | the report template only shows a run the step runner saved: [rebuild the report](#rebuild-the-report) with the run folder's full path, or [run the wrapper](#with-the-wrapper) |
| "Cannot write to the output folder", or "Download failed … the cache folder is not writable" | `output.dir` or the cFMD cache is read-only (a `:ro` mount; the image's `/work` when `output.dir` is empty) or owned by root (for example an `out/` that Docker created): set a writable `output.dir`, or see [Container outputs are owned by root](../troubleshooting.md#container-outputs-are-owned-by-root) |
| **Reopen in Container** fails to pull `ghcr.io/ilivius/tabflux:1.7.0` | the image is not on the registry, or not public; build it locally under that name ([what you need](#what-you-need-for-the-dev-container)) |
| step 02 stops with "TabPFN v3.5 weights are not in the model cache (…) and no TabPFN key is set" | no weights in `~/.cache/tabpfn` and no key in the container: store the key file, or export `TABPFN_TOKEN` before VS Code starts and rebuild the container ([TabPFN-3.5 weights](#tabpfn-35-weights)) |
| step 13 stops with "TabPFN failed (train): …TabPFNLicenseError…" | a wrong key, a licence not accepted, or no connection to Prior Labs ([TabPFN](../troubleshooting.md#tabpfn), also for other "TabPFN failed" errors) |
| "TabPFN Python not found at '…'" (workstation) | the message names the setting that chose the path: if `runtime.tabpfn.python` or `TABPFN_PYTHON` is set, fix or empty it; otherwise give the environment's full path in `runtime.tabpfn.env_name` |
| a step's plots do not appear | the file ran with a plain `source()`: add `print.eval = TRUE` ([rule 6](#rules-for-any-editor)). In VS Code, R must also run in the terminal **R: Create R Terminal** opens, not one started by typing `R` |
| no autocompletion, no hover help (VS Code, container) | the image has no `languageserver` package, so the dev container turns the R extension's language server off |
| a change to `.devcontainer/` or to a host variable has no effect | F1 → **Dev Containers: Rebuild Container** |

## References

1. Boettiger C (2015). An introduction to Docker for reproducible research. *ACM SIGOPS
   Operating Systems Review* 49(1):71–79. <https://doi.org/10.1145/2723872.2723882>
2. Pimentel JF, Murta L, Braganholo V, Freire J (2019). A large-scale study about quality
   and reproducibility of Jupyter notebooks. *2019 IEEE/ACM 16th International Conference
   on Mining Software Repositories (MSR)*, 507–517.
   <https://doi.org/10.1109/MSR.2019.00077>
3. Sandve GK, Nekrutenko A, Taylor J, Hovig E (2013). Ten simple rules for reproducible
   computational research. *PLoS Computational Biology* 9(10):e1003285.
   <https://doi.org/10.1371/journal.pcbi.1003285>
