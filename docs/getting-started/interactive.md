# Run it step by step

TabFlux's analysis is 19 R scripts, called steps, in `scripts/steps/`. A normal run does
not need this page: the wrapper, `scripts/run_multi_tax_levels.R`, starts the step
runner, `scripts/tabflux_run_level.R`, once per taxonomic level. The step runner runs the
19 steps one after another in a fresh R process and saves what each step prints and
draws in the run folder; the report template, `analysis/tabflux.qmd`, then lays out
those saved parts as the HTML report. A `docker run` of the image, as in the
[quick start](quick-start.md), is such a normal run.

To follow a run yourself, with every object left in R to inspect, run the steps by hand
in an editor, in order, in one R process. Two routes:

| route | R and packages | editor |
|---|---|---|
| [in the container](#vs-code-in-the-container) (recommended) | the image's: R 4.5, date-pinned packages, Quarto, TabPFN, CUDA; the software of a container run | VS Code with the repository's dev container |
| [on the workstation](#rstudio-rstudio-server-positron) | your own R with TabFlux's packages, and the TabPFN conda environment | RStudio, RStudio Server, Positron or VS Code |

## The steps

The steps are the files `01_project_setup.R` to `19_feature_importance.R` in
`scripts/steps/`; the number in the file name is the run order. Each file starts with a
header, a block of comments that says what the step takes in, what it does and
produces, and which steps must run before it. The report has one section per step, in
the same order; step 04 has no heading of its own, because it writes the report's title
block. All 19 with their report sections:
[the 19 steps](../workflow/structure.md#the-19-steps).

To change the analysis, edit the step files in your checkout and run them from there, by
hand or with the wrapper; a `docker run` of the image runs the copy built into it. A
change made to the notebook of TabFlux 1.6.0 or earlier goes into the matching step
file: its header names the notebook chunk the code came from. Do not give that notebook
to the wrapper as its second argument, the report template: it computes, so it would
run the whole analysis a second time
([how a run flows](../workflow/structure.md#how-a-run-flows)).

## By hand and scripted

What changes when you run the steps by hand instead of with the wrapper:

| | by hand in an editor | the wrapper (step runner + report) |
|---|---|---|
| R process | the one your editor runs; every object stays there to inspect | a fresh one for each taxonomic level, which ends when the level's steps are done |
| working folder | the project folder ([rule 1](#rules-for-any-editor)) | `analysis/`, for every step |
| TabFlux's notes and warnings (e.g. `Config source: …`) | R messages and warnings, in the console | printed text: in the report, the console and the step's `output.txt` |
| other messages and warnings (e.g. from R packages) | the console | the console and the step's `output.txt`, never the report |
| figures | the editor's plot pane or tab ([rule 6](#rules-for-any-editor)) | PNG files of 10 × 7 inches at 300 dpi in `report_parts/<step>/`, shown in the report |
| run-folder files | models, per-fold results, `metrics/`, `figures/` | the same, plus `report_parts/` |
| report | none: run the [wrapper](#with-the-wrapper) afterwards; it reuses what the run folder holds | one HTML file per taxonomic level |

Run by hand, R holds back the warnings of a `source()` call until the step has finished,
and above ten it only counts them: `warnings()` lists them. The environment variables a
run by hand reads (`TABFLUX_CONFIG` and, when set, `TABFLUX_WORKDIR`,
`TABFLUX_NOTEBOOK_PATH`, the `TABPFN_*` variables and the tokens) are described under
[environment variables](../reference/configuration.md#environment-variables). No step
reads `TABFLUX_RUN_DIR`: you need it only to [rebuild a report](#rebuild-the-report).

## Rules for any editor

1. **Work from the project folder**, the one that holds `config.yaml`, `R/`, `input/`
   and `scripts/`. The paths on this page start there, and step 01 looks for the
   project there.
2. **Choose the configuration first.** In the R console, before the first step:

    ```r
    Sys.setenv(TABFLUX_CONFIG = "config_cfmd_demo.yaml")
    ```

    A relative path is taken from the project folder. Without the variable, step 02
    reads `config.yaml`, the template for your own data.

3. **One taxonomic level.** `dataset.tax_level` must name a single level. With several,
   step 03 stops ("Multiple taxonomic levels detected") and points to the wrapper, which
   runs the levels one at a time.
4. **Restart R first.** Step 02 connects R to TabPFN's Python environment, which works
   only if nothing in this R process has started another Python before. After a
   restart, set `TABFLUX_CONFIG` again.
5. **In order, 01 to 19, without restarting R.** Every step uses objects the steps before
   it made. Steps 06, 07 and 08 cannot simply be run twice: step 06 changes the table it
   reads, step 08 overwrites the table with normalised values, and step 07 would draw a
   different t-SNE map. To run one of them again, start again from step 03.
6. **Run a whole step with `print.eval = TRUE`**, so that its figures appear:

    ```r
    source("scripts/steps/01_project_setup.R", print.eval = TRUE)
    ```

    `print.eval = TRUE` prints what a line leaves visible, a plot or a value not stored
    in a variable, as the console does for a line you type. Some figures of steps 07, 10
    and 14 appear only that way; a plain `source()` skips them. To go through a step
    line by line instead, open its file and run its lines one by one in the editor. To
    catch up after a restart, set `TABFLUX_CONFIG` again and run the steps before the
    one you want, in order:

    ```r
    # The 19 step files, in run order: list.files() sorts them by name.
    step_files <- list.files("scripts/steps", pattern = "[.]R$", full.names = TRUE)
    # Run steps 01 to 12, to continue with step 13 (Train models);
    # change 12 to the number of the last step to run.
    for (step_file in step_files[1:12]) {
      source(step_file, print.eval = TRUE)
    }
    ```

7. **Check the input.** After step 02 the console names the configuration it read
   (`Config source: …`). After step 03 (Set Parameters) it reports what was read; for
   the demo: `Input source: cFMD v1.3.2, 1020 samples x 4494 taxa from 18 datasets`.
8. **Results** go to the run folder in `output.dir`, the one the wrapper uses on the same
   day with the same configuration. Tuned models and per-fold results are saved there,
   and running a step again reuses them; to start over, delete the run folder or change
   `dataset.version`. A run by hand makes no report
   ([render the report](#render-the-report)).
9. **`analysis/tabflux.qmd` is the report template, not the analysis.** Its chunks only
   lay out what the step runner saved in a run folder. Running them, or Preview or
   Render, computes nothing; without `TABFLUX_RUN_DIR` the render stops.

## VS Code, in the container

The repository ships a development container (`.devcontainer/`). VS Code reopens the
repository inside the TabFlux image: the editor window runs on your computer; R, its
packages, Quarto, TabPFN and the GPU run in the container.

### What you need

| where | what |
|---|---|
| your computer | VS Code with the **Dev Containers** extension (`ms-vscode-remote.remote-containers`), installed in your local VS Code; **Remote - SSH** as well when the repository is on another machine |
| the machine that holds the repository | Docker, a checkout of the repository and, for the GPU, the NVIDIA driver and NVIDIA Container Toolkit |
| once | the TabFlux image. VS Code pulls `ghcr.io/ilivius/tabflux:1.7.0`; to use an image built from the checkout instead, build it under that name first: `docker build -t ghcr.io/ilivius/tabflux:1.7.0 .` |
| once, for TabPFN-3.5 | the weights in `~/.cache/tabpfn` on the Docker machine, or the means to download them ([TabPFN-3.5 weights](#tabpfn-35-weights)) |

### Open the repository in the container

1. Repository on another machine: F1 → **Remote-SSH: Connect to Host…**, then
   **File → Open Folder** on the repository folder itself.
2. F1 → **Dev Containers: Reopen in Container**. This turns the current window into the
   container window. To keep working on the host at the same time, open a second window
   first (**File → New Window**) and do steps 1–2 there.
3. The first time takes one to two minutes: VS Code adds a small layer to the TabFlux
   image and installs the Quarto and R extensions inside the container. Later openings
   take seconds. The status bar then reads **Dev Container: TabFlux**.
4. Check it in a terminal (**Terminal → New Terminal**; the prompt is in `/work`):

    ```bash
    R --version | head -1    # R 4.5.3
    nvidia-smi -L            # the GPU, when the host has one
    ```

| in the container | on the Docker machine |
|---|---|
| `/work` | the repository checkout; edits apply at once |
| `/work/out` | `out/` in the checkout (git-ignored): run folders, the cFMD download |
| `/home/tabflux/.cache/tabpfn` | `~/.cache/tabpfn`: TabPFN weights and the Prior Labs key |

The container runs as your own user: what it writes into the checkout belongs to you.

### Run the cFMD demo

1. F1 → **R: Create R Terminal**. It opens an **R Interactive** terminal in `/work`,
   the project folder; the steps run there.
2. In that terminal: `Sys.setenv(TABFLUX_CONFIG = "config_cfmd_demo.yaml")`.
3. Run the steps in order, one line each ([rule 6](#rules-for-any-editor)):

    ```r
    source("scripts/steps/01_project_setup.R", print.eval = TRUE)
    source("scripts/steps/02_methods_and_libraries.R", print.eval = TRUE)
    source("scripts/steps/03_set_parameters.R", print.eval = TRUE)
    ```

    and so on, to `19_feature_importance.R`. Open a step's file in `scripts/steps/` to
    read its header first, or to run its lines one by one instead.

4. For the report, run the wrapper afterwards ([render the report](#render-the-report)).

Almost all the time goes into three steps (the demo on one RTX 4090 workstation;
26 min in all):

| steps | what they do | time |
|---|---|---|
| 01 to 12 | read the configuration and the cFMD data (downloaded the first time, seconds), build and normalise the table, select taxa | under a minute |
| 13, Train models | tune the random forest and fit the final TabPFN and random-forest models | about 1 min |
| 14, Benchmark | the three outer folds: selection, tuning and scoring in each | about 4 min |
| 15 to 18, Prediction to External Test Set | save the metrics; the demo has no test sets | seconds |
| 19, Feature Importance | SHAP for the best model, 100 samples | about 20 min |

Plots open as images in a VS Code tab; `View(x)` shows a data frame in a table viewer.
Results go to `out/<date>_TabFlux_demo_target_category_tax_sgb_saved_learners/`.

**Restart R**: close the R Interactive terminal (bin icon), open a new one with **R:
Create R Terminal**, set `TABFLUX_CONFIG` again and catch up with the loop in
[rule 6](#rules-for-any-editor).

**The full cFMD run**: the same steps with `config_cfmd_category.yaml`: 3,680 samples,
five folds, three learners, about 52 min, of which about 17 min is SHAP.

### Your own data

Put the three files in `input/` and edit `config.yaml` as described in
[your own data](your-data.md), with one taxonomic level for a run by hand.
`TABFLUX_CONFIG` is not needed for `config.yaml`. Run folders go to the repository root
(git-ignored), or to `out/` with `output.dir: "/work/out"`.

### TabPFN-3.5 weights

TabPFN downloads the weights the first time, after a one-time licence acceptance on a
Prior Labs account, and only then: with the weights in `~/.cache/tabpfn`, nothing else is
needed. For the first download:

1. Log in at <https://ux.priorlabs.ai>, accept the licence on the Licenses tab and copy
   the API key from the account page.
2. On the Docker machine, store the key where the package looks for it; the container
   reads it through the mounted cache:

    ```bash
    mkdir -p ~/.cache/tabpfn
    printf '%s' 'YOUR_API_KEY' > ~/.cache/tabpfn/auth_token
    chmod 600 ~/.cache/tabpfn/auth_token
    ```

The same `.devcontainer/` works with Positron's dev container support, which is
experimental (setting `dev.containers.enable`).

## RStudio, RStudio Server, Positron

Without the container, the steps run on the R the editor starts, with the packages
installed in it. Numbers can differ slightly from a container run, whose package
versions are pinned ([installation](installation.md#conda)).

### What you need

- **An R with TabFlux's packages**, run by the editor:
    - the conda route of [installation](installation.md#conda) installs them into the
      `tabflux-r` environment. Start RStudio from a shell where that environment is
      active; in Positron, select its R as the interpreter; in VS Code, set the R
      extension's R path to it;
    - RStudio Server runs one R for all its users, chosen by the administrator (usually
      the system R, not a conda environment). That R needs the packages listed in
      `conda/install_r_packages.R`.
- **The TabPFN environment** from the conda route (`tabflux-tabpfn35-gpu`).
- **A configuration with workstation paths.** The cFMD configurations write to
  container paths (`/work/out`). Copy one into `input/` (git-ignored) and change three
  entries:

    ```bash
    cp config_cfmd_demo.yaml input/demo_workstation.yaml
    ```

    | entry | value |
    |---|---|
    | `output.dir` | `"out"`: run folders in `out/` of the repository |
    | `input.cfmd.cache_dir` | `"out/cfmd_cache"` |
    | `runtime.tabpfn.env_name` | the TabPFN environment's full path, e.g. `"<conda root>/envs/tabflux-tabpfn35-gpu"` (`conda env list` shows it). A bare name needs step 02 to find conda by itself (on the PATH or in a standard install location), which an RStudio Server session may not; the full path always works |

### Run it

1. Restart R; in VS Code, open a new R terminal.
2. Work from the project folder: in Positron and VS Code, open the repository folder
   itself; in RStudio, type `setwd("<full path of the TabFlux folder>")` in the console.
3. In the console: `Sys.setenv(TABFLUX_CONFIG = "input/demo_workstation.yaml")`.
4. Run the step files in order, `01_project_setup.R` to `19_feature_importance.R`: a
   whole step with `source(…, print.eval = TRUE)`, or its lines one by one in the
   editor ([rule 6](#rules-for-any-editor)).

Step 01 looks for the project from the file open in the RStudio editor first, then from
R's working folder. If it stops with "Could not resolve the project root", set
`Sys.setenv(TABFLUX_WORKDIR = "<full path of the TabFlux folder>")` before step 01.

## Render the report

A run by hand makes no report: the report is put together from what the step runner
saved in the run folder, and a run by hand saves nothing for it. Run the wrapper
(below); the report of an earlier run with the wrapper can also be
[rebuilt](#rebuild-the-report) without computing again.

### With the wrapper

From the project folder, in a shell where `Rscript` finds TabFlux's packages and
`quarto` is on the PATH (in the container: a new terminal, not the R terminal):

```bash
Rscript scripts/run_multi_tax_levels.R config_cfmd_demo.yaml
```

Name the configuration the steps ran with; on the workstation, for example,
`input/demo_workstation.yaml`. The wrapper runs all 19 steps again, in a fresh R process
for each taxonomic level, and then renders the report: for the demo, it writes the run
folder and the report `tabflux_demo_sgb.html` into `out/`. On the same day and with the
same configuration it uses the run folder of your run by hand and reuses the tuned
models and per-fold results saved there. The run folder's name starts with the run
date: today, unless `output.run_date` in the configuration gives one. To reuse a run by
hand from an earlier day, set `output.run_date` to that date as it appears in the
folder's name, for example `"2026-12-04"`. If a level stops, the console says why: see
[a taxonomic level stops](../troubleshooting.md#a-taxonomic-level-stops).

### Rebuild the report

The step runner saves what each step printed and drew in the run folder's
`report_parts/`, one folder per step, and the report is put together from there. To
build it again without computing anything, for example after the wrapper stopped with
"Child render failed for taxonomic level …", give the run folder's full path in
`TABFLUX_RUN_DIR` and render the report template from the project folder:

```bash
TABFLUX_RUN_DIR=<full path of the run folder> quarto render analysis/tabflux.qmd
```

- The report is `analysis/tabflux.html`; copy it elsewhere to keep it, because the next
  rebuild overwrites it. It shows the day of the rebuild as its date, not the day of
  the run; the run folder's name carries the run date.
- Give a full path: a relative one is read from `analysis/`, where Quarto starts R.
- A rebuild needs a TabFlux checkout of the version that made the run folder (for the
  report template and `R/`), R with knitr and rmarkdown, and Quarto: no TabPFN Python,
  no GPU. The run folder can be copied to another computer and the report rebuilt there.
- When a step after step 03 failed ("Child run failed for taxonomic level …"), a
  rebuild shows how far the run got: the steps that ran, the failed step with its
  error, and "This step has not been run yet." for the rest. The failed step's
  `report_parts/<step>/output.txt` holds its whole log: what it printed, the messages
  and warnings the report leaves out, and the error. A stop before step 03 has made
  the run folder is saved nowhere: the console is its only record.
- The render stops, saying why, when `TABFLUX_RUN_DIR` is not set, or when the folder it
  names has no `report_parts/`: a mistyped or relative path, a run that stopped before
  step 03 made the run folder, or a run folder made by TabFlux 1.6.0 or earlier, which
  the report template cannot show.
- A run by hand writes nothing to `report_parts/`: a rebuild shows the last run of the
  step runner in that folder, if there was one.

## When something goes wrong

| symptom | cause and fix |
|---|---|
| "Multiple taxonomic levels detected in 'dataset.tax_level'" | `TABFLUX_CONFIG` was not set, so `config.yaml` was read, or the configuration lists several levels; restart R, then set `TABFLUX_CONFIG` or keep a single level in the configuration (the [wrapper](#with-the-wrapper) runs several, one at a time), and start again from step 01 |
| "reticulate is already initialized to '…' instead of '…'", or "reticulate bound to '…' instead of '…'" | another Python was started in this R process before step 02, for example by an earlier run with another configuration; restart R and run the steps again from step 01 |
| "TABFLUX_RUN_DIR is not set" or "No report_parts/ folder", from Preview, Render or `quarto render` | the report template only shows a run the step runner saved: [rebuild the report](#rebuild-the-report) with the run folder's full path, or [run the wrapper](#with-the-wrapper) |
| "Cannot write to the output folder", or "Download failed … the cache folder is not writable" | `out/` belongs to root: Docker created it for an earlier `docker run -v "$PWD/out:/work/out"`, or a run without `--user` wrote it. Give it back to your user, on the Docker machine: `docker run --rm --user 0 -v "$PWD/out:/o" ghcr.io/ilivius/tabflux:1.7.0 chown -R "$(id -u):$(id -g)" /o` |
| **Reopen in Container** fails to pull `ghcr.io/ilivius/tabflux:1.7.0` | the image is not on the registry, or not public; build it locally under that name ([what you need](#what-you-need)) |
| step 13 stops with "TabPFN failed (train): tabpfn.errors.TabPFNLicenseError: …" | there are no weights in the cache, and no valid key for an account that accepted the licence, or no connection to Prior Labs; see [TabPFN-3.5 weights](#tabpfn-35-weights). Any other "TabPFN failed" error: see [troubleshooting](../troubleshooting.md#tabpfn) |
| "TabPFN Python not found at '…'" (workstation) | step 02 could not find the TabPFN environment from its name; give its full path in `runtime.tabpfn.env_name` |
| a step's plots do not appear | the file ran with a plain `source()`: add `print.eval = TRUE` ([rule 6](#rules-for-any-editor)). In VS Code, R must also run in the terminal **R: Create R Terminal** opens, not in one started by typing `R` |
| no autocompletion, no hover help (VS Code, container) | the image has no `languageserver` package; the dev container turns the R extension's language server off |
| a change to `.devcontainer/` or to a host variable has no effect | F1 → **Dev Containers: Rebuild Container** |
