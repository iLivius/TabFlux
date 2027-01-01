# Troubleshooting

**What this page covers.** The messages a TabFlux run stops or warns with, what each one
means and what to change. Search the page for the first words of the message. In the
quotes, `…` stands for the part that changes, and `<learner>` for the learner's name in
`methods.pick` (for example `ranger`).

**The problem.** An error can come late in a run: inside an outer fold, during the
tuning, or in a rerun that reads back saved results. Grouped evaluation, which data from
several studies, sites or fields call for
([Roberts et al. 2017](https://doi.org/10.1111/ecog.02881)), adds failures of its own: a
fold's training part can lose a class or keep a single group. A failure patched without
a word, or a rerun that mixes two designs, gives numbers that look valid and are not.

**How TabFlux handles it.** The configuration, the input and the class balancing are
checked before any fit ([The run stops at the start](#the-run-stops-at-the-start)), and
the folds before the first fit ([Grouped designs](#grouped-designs)). A failed step is
named on the console and, once the run folder exists, its log is kept
([A taxonomic level stops](#a-taxonomic-level-stops)).
Every answer of the majority-class stand-in is recorded
([The majority-class stand-in](#the-majority-class-stand-in)), and a rerun stops rather
than reuse results made from other input, on other folds or with the other design
([Caching and reruns](#caching-and-reruns)).

## A taxonomic level stops

**Table 1.** Where a run can stop: six places in run order (the wrapper, the step runner
that runs the 19 step files of a level, the Quarto render;
[How a run flows](workflow/structure.md#how-a-run-flows)), and a stop by hand at any time.

| No. | where it stops | last lines on the console | what is saved | what to do |
|---:|---|---|---|---|
| 1 | the wrapper, before any level | its own message, for example `Path not found: …`, `Quarto CLI not found in PATH.` or `Cannot write to the output folder '…' (output.dir).` | nothing | [Table 2](#set-up-and-configuration) |
| 2 | the step runner's start, or steps 01–03 before the run folder exists | `The run stopped: The step runner needs the R package '…'`, `Could not find the TabFlux folder from '…'`, or `Step <step> failed: <message>` | nothing; a `report_parts/` folder already there is from an earlier run | install the package (the image and `conda/install_r_packages.R` have it); for the folder, start in `analysis/` or the project folder, or set `TABFLUX_WORKDIR`; otherwise Table 2 |
| 3 | step 03's check of the run folder | `The run stopped: Step 03 made a different run folder from the one the wrapper expects.`, then both paths | nothing | the part of the paths that differs (output folder, date, id, version, target or level) points to the setting; remove any `TABFLUX_CONFIG` or `TABFLUX_RUN_DIR` line from `.Renviron` files |
| 4 | a step from the end of step 03 to step 19 | `Step <step> failed: <message>`, `Its output is in <run folder>/report_parts/<step>/output.txt`, `Run folder: <run folder>` | the failed step's `output.txt` (printed text, messages, warnings, the error) and every earlier step's output | the section that quotes the message |
| 5 | any step: the step runner killed from outside (`… with status 137.`) | the last `== Step <step> started` line, then `Status 137 means the step runner was killed from outside, …` | the output of every step finished after the run folder was made | most often lack of memory (`docker stop` or a job's time limit do the same): lower `execution.num_jobs` or `execution.num_threads`, or add memory ([Memory, workers and run time](#memory-workers-and-run-time)); a rerun reuses the saved tunings and fold predictions. After `docker stop` or a time limit, the lock stays (`Another TabFlux run …`, Table 2) |
| 6 | the Quarto render, or the copy of the report into the output folder | Quarto's own error, then `Child render failed for taxonomic level '…'`; or `Could not write the report to …` | every step | fix the cause (Quarto's error, a full disk), then start the run again, on a later day with `output.run_date` set to the run folder's date: it reuses what was saved ([What a rerun reuses](reference/output.md#what-a-rerun-reuses)), runs the later levels and updates the multi-level folder. For this level's report alone, [rebuild it](getting-started/interactive.md#rebuild-the-report) |
| 7 | any step or the render: Ctrl+C, or a plain `kill` of the step runner or Quarto | `Run stopped by Ctrl+C or kill at <step> (level=<level>).` | the output of every finished step, the finished tunings and fold predictions | start it again: a rerun reuses them ([What a rerun reuses](reference/output.md#what-a-rerun-reuses)) |

Places 2 to 5 end with
`Child run failed for taxonomic level '…': the step runner stopped with status …`;
`… with status 1.` (places 2 to 4) goes on
`Its last lines above say why and, when the failed step's output was saved, where.` Any
stop ends the wrapper: no report for the level, no later levels, no update of the
multi-level folder. `logs/run_outcome.tsv` in the output folder names the step and its log
([The outcome file](reference/output.md#the-outcome-file)). In a check (`--check`), the
last message starts with `Check failed` instead of `Child run failed`. A step that failed
after step 03 ends like this:

```text
== Step 13_train_models started
== Step 13_train_models failed (…)
Step 13_train_models failed: <message>
Its output is in <run folder>/report_parts/13_train_models/output.txt
Run folder: <run folder>
```

**Ctrl+C has no effect in a container** started without `-it`, as in the commands of this
manual. Add `-it` to `docker run` to stop a run with Ctrl+C. `docker stop` ends it too, but
adds no row to `logs/run_outcome.tsv` and leaves the lock (`Another TabFlux run …`, Table 2).

To list every warning of a run: `grep -h "Warning:" <run folder>/report_parts/*/output.txt`
(TabFlux's and R's warnings both start with `Warning: ` there).

## The run stops at the start

These messages stop a run before any model is fitted. The values each key accepts:
[Configuration](reference/configuration.md).

### Set-up and configuration

**Table 2.** Messages that stop a run, or warn, before any data are read. "From" says
where the check runs: the wrapper; "config" = while the config is read (by the wrapper,
then step 02); a number = the step; step runner = while it saves a step's output.

<div class="tf-messages" markdown>

| message (beginning) | from | cause | what to do |
|---|---|---|---|
| `Path not found: …` | wrapper | the config or report template named on the command line does not exist | a relative path counts from where you started the wrapper, then from the project folder |
| `Could not find the project root …` | wrapper | started outside the repository | run it from the repository root, or by its path inside it |
| `Could not resolve the project root.` | 01 | steps run by hand cannot find the project folder | set `TABFLUX_WORKDIR` |
| `Config file not found at '…'` | 02 | `TABFLUX_CONFIG` names a missing file (steps run by hand) | the config's full path |
| `Quarto CLI not found in PATH.` | wrapper | Quarto missing, or not on the `PATH` | install it; the image has it |
| `Parameter 'tax_level' must be one of …` | wrapper, 03 | an unknown level name | [Configuration](reference/configuration.md#dataset) |
| `dataset.tax_level: no feature is named at …` | wrapper | no feature has a name at that rank (counts in the first line, `Features named per level: …`) | remove the rank, or choose a higher one |
| `Multiple taxonomic levels detected in 'dataset.tax_level'.` | 03 | a list of levels, steps run by hand | the wrapper, or a single level |
| `output.dir '…' does not exist and could not be created.` | wrapper | no right to create it | create it, or another `output.dir` |
| `output.dir starts with '~' …` | wrapper | in the container, `~` is deleted with the container | `/work/out`; steps run by hand (also in the VS Code dev container) are not checked: use `/work/out` there too |
| `Cannot write to the output folder '…' (output.dir).` | wrapper, 03 | read-only (a `:ro` mount, or the image's `/work` when `output.dir` is empty) or another user's | the writable mount (`"/work/out"`); owned by root: [below](#container-outputs-are-owned-by-root) |
| `Cannot write to the run folder '…'.` | 03, step runner | the run folder, or a step's folder in it, owned by root | [below](#container-outputs-are-owned-by-root) |
| `This run must write into folders or files that an earlier run left in output.dir …` | wrapper | owned by root or read-only; up to five listed; no level was run | [below](#container-outputs-are-owned-by-root), or delete them |
| `Another TabFlux run is using the run folder '…' (…)` | wrapper | a second run with the same date, id, version, target and level (the brackets give its config, start time, process and machine; for a container, the container's ID), or a lock left by `docker stop`, `docker kill` or `kill -9` | wait, or a new `dataset.version` (quoted, for example `"2"`); with no other run active, delete `<run folder>.lock` in the output folder |
| `Note: your user cannot write to …, so the outcome of the run will not be recorded there. …` / `Note: the outcome of this run (…) could not be added to …` | wrapper | a note, the run is not affected: `logs/` or `logs/run_outcome.tsv` in the output folder belongs to another user, or the disk is full | nothing, or [give it back to your user](#container-outputs-are-owned-by-root) |
| `Config keys not recognised and ignored …` | config | a warning: a misspelt or misplaced key is ignored, so its setting keeps the default; the closest known key is suggested | correct the key |
| `'…' in the config must be a block of settings …` | config | a block such as `execution:` given as a value or a list | the block's name on its own line, its keys indented below |
| `… must be true or false (got '…').` | config | an on/off key with another value, such as `yes` in quotes | `true` or `false` |
| `dataset.… was read as …, not as text …` | config | an unquoted `dataset.id` or `dataset.version` read as a number or yes/no (1.10 becomes 1.1) | quote it; to continue an earlier run, the value the message gives |
| `dataset.… '…' may contain only letters, digits, '.', '_' and '-' …` | config | a space, bracket or slash in `dataset.id` or `dataset.version` | for example `run-2` |
| `methods.pick is empty: …` / `Unknown methods: …` | 02 | no learner, or an unknown name (for example the old `methods.pick: all`) | list the learners by name |
| `Conflict: 'mlp' (mlr3torch) and 'tabpfn' (reticulate/Conda) cannot run in the same R session.` | 02 | both picked (`pick_method` = `methods.pick`) | two configs |
| `R package(s) not installed: …. A check installs nothing; …` | 02 | a check (`--check`) without all R packages; a run would try to install them | `Rscript conda/install_r_packages.R` |
| `'mlp' needs the libtorch backend, which is not installed.` | 02 | torch without libtorch | the install command in the message, or drop `mlp` |
| `… must be a whole number of 1 or more (got '…').` | 03 | another value for `execution.num_threads`, `num_jobs` or an `importance` SHAP count (`shap_max_rows`, `shap_sample_size`, their `tabpfn_` forms) | a whole number (`num_threads`, `num_jobs` also `auto`); to explain every sample, a `shap_max_rows` at least the number of training samples |
| `execution.future_globals_max_gb must be a plain number of GB …` | 03 | a unit (`8GB`) or text | a number such as `8`; `.inf` = no limit |
| `execution.log_threshold must be one of: off, fatal, error, warn, info, debug, trace, all (got '…').` | 03 | another word, such as `warning` | one of those, in quotes |
| `<key> must be one of: … (got '…')` | 03 | a value outside the list, for example of `preprocessing.normalization`, `preprocessing.smote`, `evaluation.outer` or `importance.method` | a listed value (`smote` in quotes) |
| `… must be a fraction above 0 and at most 1 …` / `… must be a fraction from 0 to below 1 …` | 03 | `preprocessing.samples_to_keep`, `feat_to_keep` or `visualization.prevalence_threshold` in per cent | a fraction: 0.3 = 30 % |
| `input.cfmd.completeness_threshold must be a number from 0 to 100, in percent …` | 03 | outside 0 to 100 (a fraction such as 0.99 only warns) | per cent without %: 99 |
| `evaluation.test_split must be 0 (no internal test set) or a fraction below 0.5 …` | 03 | half the samples or more | 0, or below 0.5 |
| `… names a file that does not exist: '…'.` | 03 | a wrong `input.*` path, or in the container a file outside the `-v` mounts | a path not starting with `/` is read from the TabFlux folder |
| `No training input configured …` / `Both input layouts are configured …` | 03 | neither, or both, of `counts_path` + `taxa_path` and `asv_path` | one layout |
| `input.test_counts_path is set but input.test_meta_path is not.` / `The external test set must be aggregated to the '…' level …` | 03 | half an external test set | the missing path ([The external test set](getting-started/your-data.md#the-external-test-set)) |
| `An external test set is not supported for SGB features …` | 03 | an external test set at `dataset.tax_level: SGB` (species-level genome bin) | empty `input.test_counts_path`, or a rank such as species |
| `evaluation.outer = 'lodo' needs dataset.group …` | 03 | leave-one-group-out without a grouping column | name the column, or another `outer` |
| `dataset.group and dataset.pta both name '…'.` | 03 | a held-out group leaves no samples to compare fairness within | another column, or empty `pta` |
| `visualization.downsample_threshold and visualization.downsample_size must be whole numbers …` / `… there must be at least that many.` | 03 | ordination settings that do not fit together | lower `downsample_size` or raise `downsample_threshold` |
| `output.report_title and output.report_author cannot contain a backslash …` | 04 | a `\` in either | remove it, or `/` |
| `Download failed: … (the cache folder is not writable: …)` | 03, cFMD | `input.cfmd.cache_dir` in an `out/` owned by root | [below](#container-outputs-are-owned-by-root) |

</div>

### Container outputs are owned by root

The container ran without `--user "$(id -u):$(id -g)"` (which runs it as your own user),
or Docker created a missing `out/` itself: the folders it wrote belong to root, and the
four Table 2 messages that link here follow (in the cFMD configurations, whose cache is
in `out/`, `Download failed: …` can come first).

Run `mkdir -p out` before the first `docker run`, and add `--user` next time. To take over
what is there, without administrator rights:
`docker run --rm --user 0 -v "$PWD/out:/o" ghcr.io/ilivius/tabflux:1.8.0 chown -R "$(id -u):$(id -g)" /o`.
Do it before a rerun on the same day, which writes into the same root-owned run and
`*_multi_tax_results/` folders (named by date, id and version). The step runner started
without the wrapper gives R's own messages instead:
`The run stopped: cannot open the connection`, or
`cannot open file '…_multi_tax_results/…csv': Permission denied`.

### Reading your files (step 05)

**Table 3.** Messages from the steps that read the tables: step 05 for the training data,
step 18 for an external test set. The format rules:
[Your own data](getting-started/your-data.md#what-tabflux-checks-before-fitting).

<div class="tf-messages" markdown>

| message (beginning) | step | cause | what to do |
|---|---|---|---|
| `Sample name(s) appear more than once in …` | 05 | the same sample name twice in a table | one column (or row) per sample |
| `No sample ID is shared by the count table '…' (…) and the metadata '…' (input.meta_path).` | 05 | the first metadata column does not hold the count table's sample names, written the same way (the first names of each are listed); R's `write.csv()` without `row.names = FALSE` adds a first column of row numbers | the sample names in the first metadata column |
| `Sample ID(s) listed more than once in the metadata '…' (input.meta_path) with different values: …` | 05 | one sample, two different rows | one row per sample; identical repeated rows only give the note `Metadata: … sample ID(s) listed more than once with the same values …` (the first is used) |
| `The training count table (…) has … column(s) that are not counts: …` | 05 | text in a sample column, usually `sequence` or `taxonomy` | `sequence` belongs in the taxon table (`input.taxa_path`); a table with a `taxonomy` column is a single-file table: `input.asv_path`, with `counts_path` and `taxa_path` empty |
| `… feature(s) in '…' have no row in the taxon table '…'. First missing: …` | 05 | counts and taxa from different runs; or, if a sample ID is named, samples as rows | the files of one run, or transpose the count table (features as rows) |
| `dataset.tax_level is 'SGB', but the … table carries DNA sequences …` | 05 | SGB is only for MetaPhlAn profiles | `asv` or a rank such as `genus` |
| `Column '…' of the taxon table holds mostly values with the prefix …` | 05 | shifted rank columns: a taxonomy string with an extra rank, split by position | name each column after the rank its prefixes show, or a `taxonomy` column |
| `Taxon table has neither a '…' column nor a 'taxonomy' column.` | 05 | no column for the rank; QIIME 2's `Taxon` is not recognised | rename `Taxon` to `taxonomy`, or ASV level |
| `… data: none of the … features is named at the '…' rank.` / `No features carry a taxonomic assignment at the requested rank.` | 05 | as the message says: a rank column of empty cells or placeholders such as `uncultured`; `No taxonomy string contains ';'` (MetaPhlAn and Kraken2 "mpa" exports use a vertical bar); or no string names the rank | a higher rank, or `;` as separator; the wrapper finds most before step 01 (Table 2) |
| `The same sequence appears more than once in the input …` | 05 | duplicated sequences | sum their counts first |
| `Feature table contains non-numeric columns after coercion.` | 05 | text left in the count table | clean the table |
| `Target '…' not found in metadata. Available: …`; the same for `Grouping column (dataset.group) '…'` and `PTA column '…'` | 05 | a column not in the metadata | a name from the printed list |
| `Grouping column '…' contains missing values after filtering.`; the same for the PTA column | 05 | samples without a group | fill the values, or leave the key empty |
| `Removed leading/trailing spaces from … '…' label(s).` | 05 | a note: `"Healthy "` and `"Healthy"` were read as one class | nothing |
| `The outcome column '…' (dataset.target) has label(s) that usually mean 'missing': …` | 05 | a warning: labels such as `NA` are kept as classes | blank those cells to drop the samples |
| `… has labels that differ only in upper/lower case: …` | 05 | a warning: `Healthy` and `healthy` stay separate classes | write them alike if one class |
| `input.test_counts_path ('…'): column(s) … do not hold counts.` | 18 | taxonomy or text in the external count table | feature ID first, one count column per sample; taxonomy in `input.test_taxa_path` |
| `None of the … external samples has reads in the … taxa the models were trained on …` | 18 | another marker, taxonomy or, at ASV level, another amplified region or trimming | check both datasets; to finish without it, set `input.test_counts_path: ""` |
| `… external sample(s) have the same ID as a training sample (input.meta_path): …` | 18 | a warning: if they are the same samples, their external scores are not an independent test | remove them from one side; ignore it if only the names coincide |

</div>

### Classes, taxa and class balancing (steps 06 to 10)

**Table 4.** Messages from the steps that decide the classes and taxa, normalise the
counts and check the class balancing.

<div class="tf-messages" markdown>

| message (beginning) | step | cause | what to do |
|---|---|---|---|
| `Dropping … class(es) with fewer than … samples (preprocessing.min_samples_per_class): …` | 06 | a note: classes below the threshold are removed | lower `preprocessing.min_samples_per_class` to keep them |
| `No class left in the target column '…'` / `Only 1 class left in the target column '…' — a classifier needs at least two.` | 06 | the class filter left fewer than two classes (named with sizes) | lower `min_samples_per_class`, or more data |
| `dataset.positive_class is '…', but the classes of '…' after filtering are: …` | 06 | a misspelt class, another case, an unquoted `yes` or `no` (read as true or false), or a filtered class | the class exactly as in the metadata, in quotes |
| `… sample(s) have no reads in the … taxa kept by preprocessing.feat_to_keep = …` | 06 | the taxa kept carry none of their reads | raise `feat_to_keep` (1 = all) |
| `PTA column '…' has fewer than two groups after filtering.` | 06 | `dataset.pta` lost its groups | another column, or empty `pta` |
| `Too few taxa are left for the ordination plots of Inspect Data …` | 07 | `visualization.prevalence_threshold` leaves fewer than two taxa | lower it (0.05 = 5 % of samples), or raise `feat_to_keep` |
| `normalize_abundance: negative counts found.` | 08 | log- or CLR-transformed values (CLR: centred log-ratio) | raw counts or relative abundances |
| `preprocessing.smote = '…' and evaluation.prior_correction = true both correct for class imbalance …` | 10 | a named balancing method with the default decision rule, where balancing would apply ([Class balancing](workflow/data-preparation.md#class-balancing)) | `smote: ""` (automatic) or `none`, or `prior_correction: false` |
| `preprocessing.smote = 'blsmote' cannot be used: …` | 10 | Borderline-SMOTE builds new samples only from minority samples near the class border ([Han et al. 2005](https://doi.org/10.1007/11538059_91)) and stops whenever a training part has too few of them | `smote`, `adasyn` or `balance` |

</div>

## TabPFN

**Table 5.** Messages from TabPFN or its Python environment, and the route (container,
conda, both, or steps run by hand) on which each appears. Step 02's output is
`report_parts/02_methods_and_libraries/output.txt`.

<div class="tf-messages" markdown>

| message (beginning) | route | cause | what to do |
|---|---|---|---|
| `HF_TOKEN missing.` | both, `model_version` v2.x | no Hugging Face token | `HF_TOKEN=hf_…` in `~/.Renviron`; a container does not read the host's file ([Environment variables](reference/configuration.md#environment-variables)) |
| `TabPFN … weights are not in the model cache (…) and no TabPFN key is set, so TabPFN cannot run.` | container (the image sets `TABPFN_NO_BROWSER`) | step 02 found neither weights nor key; also with `learner_fallback: true` | pass the key (`-e TABPFN_TOKEN`), mount the weights at the path given (`/work/.cache/tabpfn` in the image), or drop `tabpfn` |
| `TabPFN failed (train): … TabPFNLicenseError: … no interactive terminal is available` | conda, without `TABPFN_NO_BROWSER` | the licence step needs a browser, which a wrapper run lacks | the licence paragraph below |
| `TabPFN failed (train): … TabPFNLicenseError: … browser login is disabled (TABPFN_NO_BROWSER is set)` | both | no valid `TABPFN_TOKEN` for an account that accepted the licence | the licence paragraph below |
| `… Could not reach the license server …` | both | no connection to Prior Labs | check the network; cached weights need none |
| `TabPFN failed (train): <other error>`, `TabPFN failed (predict): …`, `TabPFN returned no probabilities for some samples (NaN).` | both | TabPFN's error (after the colon), or no answer for some samples; the step stops, in a new run usually step 13 | fix the cause and run again. With `learner_fallback: true` the stand-in answers instead (after NaN, for every sample of that prediction): after the fix, rerun in a new run folder ([The majority-class stand-in](#the-majority-class-stand-in)) |
| `TabPFN Python not found at '…', …` | conda | the path tried does not exist; the message names the setting that chose it (`runtime.tabpfn.python`, `TABPFN_PYTHON`, or `runtime.tabpfn.env_name` with the conda root) | as the message says; order and defaults: [Configuration](reference/configuration.md#runtimetabpfn) |
| `Python '…' failed the TabPFN import check: …` | conda | a missing package, or, with `Check runtime.tabpfn.model_version …`, a wrong version name | complete the environment, or quote the version (`"v3.5"`); a `libmkl` file named: next row |
| `… undefined symbol: XML_SetHashSalt16Bytes` (in the import check) | conda | the R environment is older than TabPFN's: R has loaded its own `libexpat`, which lacks a function TabPFN's Python needs | create the R environment again ([Conda](getting-started/installation.md#conda)) |
| `libmkl_*.so` not found | conda, v2.5 environment | its conda-forge PyTorch finds MKL only through `LD_LIBRARY_PATH`, which the wrapper sets | for a run by hand, first `export LD_LIBRARY_PATH="$LD_LIBRARY_PATH:$(conda info --base)/envs/tabflux-tabpfn-gpu/lib"` in the shell that starts R or the editor; a rebuilt report needs none |
| `TabPFN model version '…' … has no 'v'; using 'v…'.` | both | a note | write it in quotes with the `v` |
| `reticulate is already initialized to '…' instead of '…'.` / `reticulate bound to '…' instead of '…'.` | steps run by hand | this R process already runs another Python | restart R, run again from step 01 ([When something goes wrong](getting-started/interactive.md#when-something-goes-wrong)) |
| no message; the run is very slow | both | step 02 says `TabPFN device: CPU (torch finds no usable GPU; …)`, or SHAP explains TabPFN on many taxa | for the GPU, `--gpus all` and the NVIDIA container toolkit ([GPU](getting-started/installation.md#gpu)); for SHAP, [Memory, workers and run time](#memory-workers-and-run-time) |

</div>

**The licence.** TabPFN 3.5 (the default) downloads its weights only for a Prior Labs
account that accepted the licence; a missing key, a rejected one and an unaccepted
licence give the same `TabPFNLicenseError`. Cached weights (`~/.cache/tabpfn/`, in the
image `/work/.cache/tabpfn`) need no key and no network; step 02's log says which case
applies (`TabPFN v3.5 weights: found in the model cache; no key needed.`). Setup:
[TabPFN weights](getting-started/installation.md#tabpfn-weights) (container),
[TabPFN variables and weights](getting-started/installation.md#tabpfn-variables-and-weights)
(conda).

## The majority-class stand-in

**Warnings about the majority-class stand-in** — with `preprocessing.learner_fallback: true`,
a fit or prediction of the learner the warning starts with failed or lacked probabilities, and mlr3's
`classif.featureless` (which ignores the taxa) answered. Most warnings name the result
(the `where` values of `stand_in_log.csv`,
[Output files](reference/output.md#metrics-the-benchmark)), what was answered for and
why. Two do not: `<learner>, refit: the fit of the chosen setting failed (…)`
(step 13; nested: `<learner>, outer fold <n>, refit: …`), whose predictions are recorded
where they are made, and the warning after the benchmark table, which counts the outer
folds whose test part the stand-in answered for. Such scores are the stand-in's
([When a fit or a prediction fails](workflow/learners.md#when-a-fit-or-a-prediction-fails)).
Every answer is in `metrics/stand_in_log.csv` (header line only = never, as in the
amplicon demo), the folds concerned in column `stand_in` of `metrics/fold_metrics.csv`.

Fix the cause, then run again in a new run folder (change `dataset.version`), or delete
the learner's `<learner>_tuned_instance.rds` and `<learner>_tuned_learner.rds` and the
`outer_fold_*/` folders: a rerun into the same folder reuses the saved answers and
reports them again, even with `learner_fallback: false` (under which the first new
failure stops the run).

**`Outer fold <n>: the saved predictions of … in … have no record of the majority-class stand-in (stand_in.csv)`**
— a rerun read back predictions saved without the fold's `stand_in.csv`, so column
`stand_in` of `metrics/fold_metrics.csv` says `not recorded`. Delete the fold's
`predictions_*.rds` and run again.

## Grouped designs

Folds of whole groups can leave a training part without a class, with one sample of it
or with a single group, and a test part with one class. Step 09 checks the outer folds
and step 10 the tunings before the first fit; feature selection and each tuning warn
about their own folds. Why, and designs that avoid it:
[When it does not work, and what to do instead](workflow/grouping.md#when-it-does-not-work-and-what-to-do-instead).

**`… of … outer folds test samples of a single class: …`, or AUC is `NA`** — the held-out
group holds one class (`class_counts` in `metrics/fold_metrics.csv`), so its balanced
accuracy is that class's recall, and AUC and PR-AUC are undefined
([Fawcett 2006](https://doi.org/10.1016/j.patrec.2005.10.010)). (Equal balanced and plain
accuracy alone are no sign: they match whenever the group's classes are the same size, as
in the amplicon demo's 8 + 8 per field.) Use `evaluation.outer: cv` with few folds (several
groups per fold), or groups that contain every class.

**`In … of … outer folds the training part has no sample of class(es) …`** — step 09:
all groups carrying those classes are held out together, so their samples are scored
wrong; step 14 repeats it per fold
(`Outer fold <n>: class(es) … occur in the held-out part but not in the training part; …`),
naming the run's learners that cannot be fitted then (Table 6). Add groups that carry the
classes, merge or drop the classes, or set `preprocessing.learner_fallback: true`.

**Fewer folds than asked for** — capped by the groups (without groups, by the rarest
class): `Outer folds reduced from … to … (rarest class / number of groups).`, or for a
tuning `<learner>, tuning: inner folds reduced from … to … (number of groups in the training part).`
(nested: `<learner>, outer fold <n>, tuning: …`). With `repeated_cv` and one group per
fold, every repeat would hold out the same groups, so plain `cv` runs, with a note that
`evaluation.outer_repeats` (or `inner_repeats`) has no effect
([The inner loop](workflow/evaluation.md#4-the-inner-loop)).

**Table 6.** What each learner does on a training part that lacks a class, keeps one
sample of it or keeps a single group, with `preprocessing.learner_fallback: false`.
"Stops" = the run ends with the learner's own error, quoted; with `true` the stand-in
answers for that fit, and the answer is recorded.

| training part | glmnet | svm | ranger, kknn, xgboost, mlp, tabpfn | any learner with `smote: adasyn` | the warning that names it |
|---|---|---|---|---|---|
| lacks a class | stops: `one multinomial or binomial class has 1 or 0 observations` | stops only when a single class is left (always on a two-class target): `Model is empty!` | fitted without the class, whose samples are scored wrong; ranger's warning `Dropped unused factor level(s) in dependent variable` means this | stops: `missing value where TRUE/FALSE needed` | `<learner>, tuning: in … of … inner folds the training part has no sample of class …`; `Feature selection…: in … of … folds the training part has no sample of class …`; `Outer fold <n>: class(es) … occur in the held-out part …` |
| keeps one sample of a class | stops, as above, unless `smote: balance` copies the sample first | fitted | fitted; xgboost and mlp with `adasyn` in a grouped tuning are likely to stop (early stopping holds back a fifth of the rows, as whole groups) | see the previous column | `glmnet, tuning: in … of … inner folds the training part keeps a single sample of class …`; `Outer fold <n>: the training part keeps a single sample of class(es) …` (glmnet only) |
| keeps a single group | feature selection and every tuning stop: `… the training part keeps a single group (dataset.group) …` | as glmnet | as glmnet | as glmnet | the stop is the message |

**`Stopped before training: a tuning would stop the run for certain, because a class is found in a single group of its training part: …`**
— step 10: one inner training part lacks the class, and glmnet, svm on two classes or
`smote: adasyn` would stop there (Table 6); the other learners are tuned partly on folds
that cannot credit the class. On two classes, add groups that carry the class; on more,
merge or drop classes found in only one or two groups. Or set
`preprocessing.learner_fallback: true`, or `evaluation.nested: false` when the message
offers it: only when the final models are not affected and every outer training part
keeps at least 2 samples of each class.

**`… keeps a single sample of class …` or `… keeps a single sample of at least one of the classes …`**
— glmnet stops (Table 6). Under `preprocessing.fast_tuning`, glmnet is first tuned on a
tenth of each class's samples, so a class with 10 or fewer in a training part stops it
the same way without this warning: set `fast_tuning: false`. Merge or drop classes found
in only one or two groups, raise `preprocessing.min_samples_per_class`, or set
`preprocessing.learner_fallback: true`.

**`missing value where TRUE/FALSE needed`** (with `preprocessing.smote: adasyn`) — ADASYN
weighs each minority sample by its nearest neighbours of the other class
([He et al. 2008](https://doi.org/10.1109/IJCNN.2008.4633969)), and stops on a training
part without the minority class (warned above), with xgboost or mlp in a grouped tuning
(the early-stopping slice can take the group with the last minority sample), and, without
warning, when no minority sample has a majority neighbour. Use `smote` or `balance`, or
`preprocessing.learner_fallback: true`
([Class balancing](workflow/data-preparation.md#class-balancing)).

**`… the training part keeps a single group (dataset.group) …`** — selection and tuning
need two or more groups in a training part. Step 09 stops such designs first:

- `dataset.group '…' holds a single group in the training data …`: one group in all, or
  one left after `evaluation.test_split`. For one study or site, set `dataset.group: ""`;
  otherwise more groups or a smaller `test_split`.
- `Outer fold … of a nested run trains on a single group of dataset.group '…' …`: for
  example `lodo` over two groups. With 3 groups or more, `lodo` or `outer_folds` equal to
  the number of groups; with 2, more groups or `evaluation.nested: false`, at the price
  of a biased estimate ([Nested, or not](workflow/evaluation.md#3-nested-or-not)).

The forms starting with `Feature selection` or `<learner>, … tuning:` remain as a second
check, with the same advice.

**`Feature selection…: the training part has … samples (…). The small-sample mode (10 or fewer training samples) needs 5 or more groups …`**
(or `… needs a class with 5 or more training samples`) — set `preprocessing.selecting: false`
or use more samples; in an outer fold, fewer `outer_folds` or `nested: false` also help.
`Feature selection…: … of the … candidate taxa have more than one value across the … training samples, too few to select from …`
means selection was skipped and all taxa kept: check the taxon table and samples kept.

**`Feature selection…: every subset size scored 0, so the one-SE rule kept the smallest (… taxa); the data did not choose it.`**
(or `scored the same`) — in folds without a class every size scored alike, so the size
kept means nothing. Change the classes or groups as the warning says, or set
`preprocessing.selecting: false`.

**`evaluation.test_split = … reserves no sample.`** or
**`evaluation.test_split = … reserved every sample of class …`** — step 09's draw holds no
sample, or every sample of a class (with groups, whole groups). Use another
`execution.seed`, another `test_split`, or 0. `evaluation.test_split = … drew … % of the samples: …`
warns that whole groups put half the samples or more in the test set.

**`The benchmark table averages each metric over the outer folds, and …`** — some folds
tested a single class or sample, so a metric undefined there is left out of its mean;
with more than two classes, `… of … outer folds test only some of the … classes …` says
the same for balanced accuracy. Read the pooled scores in `metrics/oof_metrics.csv` too
([Metrics](reference/output.md#metrics)).

## Memory, workers and run time

Each worker is a separate R process with its own copy of the data, so memory grows with
their number ([Parallelism](workflow/learners.md#parallelism)).

**A run killed for lack of memory** (status 137, Table 1) — lower
`execution.num_jobs` (tuning workers, steps 13 and 14) or `execution.num_threads`
(feature-importance workers, step 19), or add memory (Docker Desktop: Settings >
Resources; raise a `docker --memory` or job scheduler limit). A single killed worker gives an
error of the future package (which runs the workers) about a stopped worker, for example
in `Step 13_train_models failed: …`; same remedy.

**`execution.num_jobs comes to … tuning workers, but this run may use … cores, and the future package starts at most … workers on them.`**
— step 09; the message gives the largest number that works. Set `execution.num_jobs` to it
or fewer (under `auto` it follows `execution.num_threads`: lower that, or pin
`num_jobs`), give the run more cores, or add `-e R_PARALLELLY_MAXWORKERS_LOCALHOST=1,32`
to `docker run` (slower, same numbers).

**`…: the work could not be sent to the worker processes: … more than execution.future_globals_max_gb (… GB) allows.`**
— step 19. Raise `execution.future_globals_max_gb` and rerun into the same run folder
(saved tuning and models are reused). In the tuning (steps 13 and 14) the same limit gives
the future package's own error naming `future.globals.maxSize` ("… exceeds the maximum
allowed size …" or "Will not launch future due to the size of the globals …"): same fix.

**When to switch feature selection off, and what it costs** — off
(`preprocessing.selecting: false`), every learner and SHAP in step 19 work on all taxa
left after step 06:

- Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0: about four times as long, 2 h 13 min
  instead of 31 min; SHAP alone 61.4 min instead of 7.1 min.
- cFMD demo (cFMD v1.3.2, SGB), TabFlux 1.7.0, download already cached: 7 min with
  selection; without, SHAP on all 3,953 taxa (SGBs plus a few eukaryotes with `EUK` ids)
  had not finished after 4 h, and the run was stopped.

Balanced accuracy showed no measurable difference in either demo
([How much the selection changes the result](workflow/data-preparation.md#how-much-the-selection-changes-the-result)).
Switch selection off when step 11 stops with the small-sample message or warns that every
subset size scored the same ([Grouped designs](#grouped-designs)), or to keep every taxon
when you can spend the time. Then bound step 19: lower `importance.shap_max_rows` and
`importance.tabpfn_shap_max_rows`, or set `importance.method: none`
([Cost, and how to bound it](workflow/importance.md#cost-and-how-to-bound-it)).

**TabPFN is slow** — check the `TabPFN device:` line of step 02 (Table 5).

## Caching and reruns

What a rerun reuses and checks: [What a rerun reuses](reference/output.md#what-a-rerun-reuses).
Most stops below end with
`Use a new run folder: change dataset.version (in quotes, e.g. "2") and run again.`, or,
to compute everything again in place, delete every learner's
`<learner>_tuned_instance.rds` and `<learner>_tuned_learner.rds` and the `outer_fold_*/`
folders, or the whole run folder ("delete as above"; the message writes `<method>` for
`<learner>`).

**A rerun finishes quickly, or reports the numbers of an earlier run** — it reused saved
results: step 14's log shows `predictions found on disk, fold skipped`, step 13's
`Refit from saved tuning archive: <learner>`. After changing a setting the rerun does not
compare, such as `preprocessing.fast_tuning`, change `dataset.version`.

**`The run folder … holds tunings or fold predictions made from other input files or other settings than this run uses (…). Nothing in the folder was changed.`**
— step 03 compared the input files and data settings with `input_record.csv`; the brackets
list each difference, as `<key>: other file content (md5 saved 1a2b3c4d, now 5e6f7a8b)` or
`<key>: saved …, now …`. Use a new run folder, or delete as above.

**`<learner>, … tuning: the saved tuning (…) scored its settings on other inner folds (…) than this run would use (…).`**
— `evaluation.inner`, `inner_folds`, `inner_repeats` or `dataset.group` changed, or the
samples did (`auto` chooses by the numbers of samples and groups). Step 09 stops before
any selection or tuning; steps 13 and 14 check again. New run folder, or delete as above
([The inner loop](workflow/evaluation.md#4-the-inner-loop)).

**`<learner>, … tuning: the saved tuning (…) was made on other data (… samples, … taxa) …`**
or **`… was made with the classes in another order (…) …`** — step 13 (14 for a nested
fold's tuning): the input, `evaluation.test_split`, `dataset.group`, `execution.seed` or a
preprocessing setting changed, or `dataset.positive_class` did (with two classes the
first is positive). New run folder, or delete as above.

**`Outer fold <n>: the predictions saved in … were made for other samples than this fold uses now.`**
— a folder from TabFlux 1.6.0 or earlier, or from before a change that moves samples
between folds (`execution.seed`, `evaluation.outer`, `outer_folds`, `test_split`,
`dataset.group`, samples added or removed); for a fold stopped before its predictions were
saved, the message names the fold's tuning files. Use a new run folder.

**`Outer fold <n>: the predictions saved in … were made on other data than this run uses`**,
**`… were made with the classes in another order …`** or
**`… have no record of the data they were made on …`** — step 14 checks each fold's saved
predictions against this run's data and class order, recorded in the fold's `design.csv`;
older folds lack that record. New run folder, or delete the `outer_fold_*/` folders (the
final models can stay).

**`Outer fold <n>: the predictions saved in … were made by a run with evaluation.nested: … (…), and this run has evaluation.nested: ….`**
— the two settings give different estimates
([Nested, or not](workflow/evaluation.md#3-nested-or-not)). New run folder, or delete the
`outer_fold_*/` folders (the final models do not depend on `nested`). Without
`design.csv`, the fold is judged by its saved tunings, which only a nested run writes;
tunings of only some learners stop either setting
(`which evaluation.nested setting made the predictions … cannot be told`).

**`<learner>: the saved model … cannot be read`** — a damaged final model (for example a
power cut during the save). Delete the file named: step 13 (or, with `Outer fold <n>:` in
front, that nested fold) refits it from the saved tuning. An unreadable TabPFN model is
refitted without this message.

**A rerun stops with `error reading from connection` or `no lines available in input`** —
R could not read a saved file and names none. Ctrl+C or a stopped job cannot cut a saved
file short ([What a rerun reuses](reference/output.md#what-a-rerun-reuses)), but after a
power cut or an operating-system crash some filesystems can lose the files written in the
last seconds. On a full disk the run
stops with R's `error writing to connection` or
`Could not save <file>: the file written cannot be read back in full (…)`, keeping the
earlier file: free space and run again (`Could not save` with R's reason, such as
`cannot allocate vector of size …`, means too little memory). Where the log shows the
rerun stopped:

- after `=== Outer fold <n> of …` (step 14): delete that fold's folder (`outer_fold_02/`
  for fold 2);
- after `##### Method: …` (step 13): delete that learner's `<learner>_tuned_instance.rds`
  and `<learner>_tuned_learner.rds`. The line uses the report's names: GLM elastic net =
  `glmnet`, K-Nearest Neighbor = `kknn`, Multi-layer Perceptron = `mlp`, Random Forest =
  `ranger`, Support Vector Machine = `svm`, TabPFN = `tabpfn`, XGBoost = `xgboost`.

A damaged cFMD cache index is rebuilt from GitHub when it can be reached
([The cFMD module](#the-cfmd-module)); a `*.partial-*` file is never read and can be
deleted.

**`<learner>: no tuned model, neither in memory nor in …`** — no final model for a learner
in `methods.pick`: steps run by hand ([Run it step by step](getting-started/interactive.md))
need step 13 first, and a learner added after step 13 has none.

**`Note: … already holds the cross-level tables of an earlier run; …`** and
**`Note: tabflux_<version>_<level>.html already exists in output.dir; …`** — this run
will replace them: copy them away first, or rebuild an earlier report later from its run
folder
([The report](reference/output.md#the-report)).

**A run folder made by TabFlux 1.6.0** — can be neither resumed (the fold check stops) nor
shown as a report (no `report_parts/`): start a new one with `dataset.version`
([What to change when upgrading](about/whats-new.md#what-to-change-when-upgrading)).

## Rebuilding a report

The report template, `analysis/tabflux.qmd`, computes nothing: it lays out what one run
saved in `report_parts/` ([How a run flows](workflow/structure.md#how-a-run-flows)).

**`TABFLUX_RUN_DIR is not set: this report only shows a finished run.`** — unlike in
1.6.0, `quarto render` no longer runs the analysis
([What to change when upgrading](about/whats-new.md#what-to-change-when-upgrading)). Run
the wrapper, or name a finished run folder in quotes:
`TABFLUX_RUN_DIR="<full path of the run folder>" quarto render analysis/tabflux.qmd`
([Rebuild the report](getting-started/interactive.md#rebuild-the-report)).

**`No report_parts/ folder in '…'`** — two forms:

- `…: the folder does not exist (a relative path is read from …)`: a typo, a relative path
  (read from `analysis/`), or a run that stopped before step 03. Give the full path.
- `… Only the step runner saves them.`: the steps were run by hand (run the wrapper with
  the same config, on the same day or with `output.run_date` set to the folder's date: it
  reuses the saved results and writes the report); the folder is not a run folder (`out/`,
  a `*_multi_tax_results` folder); the run stopped right after step 03; or TabFlux 1.6.0
  or earlier made it.

**`Cannot find R/tabflux_runner_helpers.R.`** — the template looks for TabFlux's files one
folder above its own: keep it in a folder directly inside the TabFlux folder, as
`analysis/` is, or set `TABFLUX_WORKDIR` to the TabFlux folder's full path.

**`Could not copy the report template to …`** — the wrapper renders a copy next to the
template (`analysis/<template>_render_*`, removed afterwards): its folder must be
writable.

**The report says "This step has not been run yet."** — a report rebuilt by hand from a
run that stopped earlier, or while this step's `output.rds` was saved. The failed step
shows under "This step stopped with an error:"; its log is
`report_parts/<step>/output.txt`.

## The cFMD module

Step 03 lists the release's files on GitHub (one API call per taxonomic level) and
downloads into `input.cfmd.cache_dir` what is not cached. The anonymous limit and
`GITHUB_TOKEN`: [Practicalities](cfmd/running.md#practicalities).

**Table 7.** Messages of the cFMD module (step 03), in the order a run meets them. Kind:
stop (the run ends), warning or note (it goes on; Set Parameters in the report shows the
line).

<div class="tf-messages" markdown>

| message (beginning) | kind | cause | what to do |
|---|---|---|---|
| `Could not list the cFMD release '…' from GitHub (…).`, then `No cached copy of '…' exists in …, so there is nothing to fall back on.` and one of the four lines below | stop | the release could not be listed, and nothing of it is cached | as the next line says |
| `GitHub has no tag, branch or commit '…' in …` | (stop, continued) | a wrong `input.cfmd.ref` or `input.cfmd.repo` (cFMD tags start with `v`: `v1.3.2`); cached releases are listed | correct the ref |
| `GitHub refused the call: anonymous calls are limited to 60 an hour per public IP address. …` | (stop, continued) | the hourly limit, shared by every machine behind the address | wait, or set `GITHUB_TOKEN` (with one set, the line says to check it) |
| `GitHub could not be reached: check the network. …` | (stop, continued) | no network | offline, copy `input.cfmd.cache_dir` from a machine that ran the same `input.cfmd.ref` |
| `GitHub answered with an error; try again later.` | (stop, continued) | GitHub's side | try again later |
| `cFMD: GitHub refused the GITHUB_TOKEN (…); retrying anonymously.` | note | an expired or wrong token | renew it |
| `cFMD: … The run uses only the files already in the cFMD cache (input.cfmd.cache_dir).` | note | the release could not be listed; the cache stands in | nothing, if the cached datasets are the ones you want |
| `cFMD: the release '…' could not be listed from GitHub, so input.cfmd.datasets: [] (all) was taken to mean the … dataset(s) in the cFMD cache.` | warning | as above, with all datasets requested | run again when GitHub can be reached, or name the datasets |
| `cFMD: input.cfmd.datasets names … dataset(s) that have no profile file in release '…': …` | stop | a misspelt name (case-sensitive; a close one is offered as `(did you mean …?)`), or a dataset with metadata but no profiles ([cFMD database](cfmd/database.md)) | correct or remove the names |
| `cFMD: input.cfmd.datasets names … dataset(s) that are not in the cFMD cache …, and release '…' could not be listed from GitHub to check them: …` | stop | offline, a misspelt name and one not yet downloaded look the same | correct the names, or run again when GitHub can be reached |
| `cFMD: cFMD_metadata.tsv of release '…' is not in the cFMD cache …` | stop | offline, metadata never downloaded | run again when GitHub can be reached |
| `cFMD: the cache index …/manifest.rds … cannot be read (…); it is ignored and rebuilt from the GitHub listing …` | note | a damaged cache index | nothing when GitHub can be reached; offline the run stops and says so |
| `cFMD: the cached … does not match release … (damaged or changed); downloading it again.` | note | a damaged or changed cached file | nothing; offline the download fails |
| `Download failed: … (…)` | stop | no network, or the HTTP status in the brackets; or `the cache folder is not writable: …` | check the network; cache folder: [Container outputs are owned by root](#container-outputs-are-owned-by-root) |
| `cFMD: … of … samples sum below input.cfmd.completeness_threshold = … % …` | warning | those profiles are dropped, listed by dataset | lower the threshold to keep them |
| `cFMD: no sample reaches input.cfmd.completeness_threshold = …` | stop | every sample below it | lower it (per cent, default 99) |
| `cFMD: … profiled sample(s) without a metadata row dropped.` | note | profiles with no row in `cFMD_metadata.tsv` | nothing |
| `cFMD: none of the profiled samples has a row in cFMD_metadata.tsv of release '…'` | stop | profiles and metadata do not match | check `input.cfmd.ref` |
| `cFMD: dataset(s) with fewer than … samples dropped: …` | note | below `input.cfmd.min_samples_per_dataset` after the filters above | lower it to keep them |
| `cFMD: no dataset has input.cfmd.min_samples_per_dataset = … samples or more …` | stop | every dataset too small; the largest is named | lower it, or add larger datasets |

</div>

**A dataset is missing from the run** — after the `input.cfmd.completeness_threshold`
filter it had fewer than `input.cfmd.min_samples_per_dataset` samples (Table 7), or its class fell below `preprocessing.min_samples_per_class` in step 06
(`Dropping … class(es) …`, Table 4). The report's Set Parameters section lists what the
cFMD module dropped and why; Preprocess Data shows what is left after the class filter.

## References

1. Fawcett T (2006). An introduction to ROC analysis. *Pattern Recognition Letters*
   27(8):861–874. <https://doi.org/10.1016/j.patrec.2005.10.010>
2. Han H, Wang WY, Mao BH (2005). Borderline-SMOTE: a new over-sampling method in
   imbalanced data sets learning. *Advances in Intelligent Computing*, LNCS 3644:878–887.
   <https://doi.org/10.1007/11538059_91>
3. He H, Bai Y, Garcia EA, Li S (2008). ADASYN: adaptive synthetic sampling approach for
   imbalanced learning. *IEEE International Joint Conference on Neural Networks*,
   1322–1328. <https://doi.org/10.1109/IJCNN.2008.4633969>
4. Roberts DR, Bahn V, Ciuti S, Boyce MS, Elith J, Guillera-Arroita G, et al. (2017).
   Cross-validation strategies for data with temporal, spatial, hierarchical, or
   phylogenetic structure. *Ecography* 40(8):913–929. <https://doi.org/10.1111/ecog.02881>
