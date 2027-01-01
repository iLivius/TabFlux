# Quick start

**What this page covers.** The two demos in the TabFlux image, which need no files of your
own: the cFMD demo (food metagenomes; the default command) and the amplicon demo (16S
profiles of field pea roots and rhizosphere). For each: command, output, and how to shorten it; then the
commands for your own data.

**The problem.** A first run must show that the container, the GPU and the TabPFN weights work,
and what TabFlux reports. Microbiome samples come in groups (studies, fields, sequencing
batches), and folds that split a group overstate how a model does on a new one
([Wirbel et al. 2021](https://doi.org/10.1186/s13059-021-02306-1)): a demo is a useful
template only if it is scored the way real data should be.

**How TabFlux handles it.** Both demos run the 19 steps with settings meant for real data:
whole datasets or fields held out, feature selection and tuning repeated inside every outer
fold, balanced accuracy as the main score, SHAP values for the best learner's final model
([The two demos at a glance](#the-two-demos-at-a-glance);
[What just happened](#what-just-happened); [Smaller and faster](#smaller-and-faster)).

A first run needs Docker on an x86-64 Linux machine, network access and a Prior Labs API key
for the weights of TabPFN (a pretrained model for tables that predicts from the training table
given as context; [Hollmann et al. 2025](https://doi.org/10.1038/s41586-024-08328-6)); a GPU
is optional ([Installation](installation.md)). With the key exported
(`export TABPFN_TOKEN=<your key>`):

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  ghcr.io/ilivius/tabflux:1.8.0
```

Each part of the command: [Container (recommended)](installation.md#container-recommended).
With neither the key nor cached weights, step 02 stops within seconds; with the weights
cached, no key is needed ([TabPFN weights](installation.md#tabpfn-weights)).

## The two demos at a glance

**Table 1.** The two demos side by side: data, question, scoring.

| | cFMD demo | amplicon demo |
|---|---|---|
| config file | `config_cfmd_demo.yaml` (the image's default command) | `config_metaflux_demo.yaml` |
| question | which of four food categories a food metagenome comes from | whether a field pea plant has root rot (`Diseased` or `Healthy`) |
| data | cFMD v1.3.2, 18 of its datasets, downloaded on first use | MetaFlux v2.7.0 ASV table of BioProject PRJNA562911 (16S V4), shipped in the image |
| features | 4,494 taxa (SGBs plus a few eukaryotes with `EUK` ids) in the input, 3,953 with reads in the 891 kept samples | 906 genera, summed from 26,835 ASVs |
| samples and classes | 891 of 1,020 after the class filter (50 samples); dairy 447, fruits_and_vegetables 159, fermented_meat 154, meat 131 | 144; Diseased 72, Healthy 72 |
| groups (`dataset.group`) | 18 datasets (`dataset`) | 9 fields (`field`), 16 samples each: 4 diseased and 4 healthy plants, root and rhizosphere of each |
| how it is scored | 3 outer folds of 6 whole datasets; nested | 9 outer folds, one field each (leave-one-field-out); nested |
| taxa kept by feature selection: final model; per outer fold | 15; 12–40 | 100; 10–150 |
| learners | TabPFN, random forest | TabPFN, random forest |
| chance level of balanced accuracy (the mean of the per-class recalls) | 1/4 = 0.250 | 1/2 = 0.500 |
| SHAP: training samples explained | 100 | 30 |
| run time | 7 min (cFMD download already cached) | 31 min |
| most memory held, on 16 threads | 11.3 GB | 9.8 GB |

SGB = species-level genome bin, MetaPhlAn's species unit; ASV = amplicon sequence variant, one
exact sequence. Selection is repeated in every outer fold, so taxa kept differ between folds
and from the final model. Run time = wall clock of the whole `docker run` on one GPU
([the workstation](../cfmd/running.md#what-it-costs)). Taxa kept and run time: cFMD demo
(cFMD v1.3.2, SGB) and amplicon demo (PRJNA562911, genus), TabFlux 1.7.0, one run each.
Memory = all R and Python processes of the run together, read every 5 s, in one run each on 16
of the workstation's 32 threads. The cFMD demo needs the most while its 16 tuning workers run,
about 0.6 GB each, so fewer threads (`execution.num_threads`) need less memory; the amplicon
demo while SHAP explains TabPFN, in one process at a time whatever the number of threads
([Memory, workers and run time](../troubleshooting.md#memory-workers-and-run-time)).

## What just happened

The cFMD demo downloads the profiles of its 18 [cFMD](../cfmd/database.md) datasets
([Carlino et al. 2024](https://doi.org/10.1016/j.cell.2024.07.039)), writes them as TabFlux's
three input files and keeps the SGBs as they are
([Blanco-Míguez et al. 2023](https://doi.org/10.1038/s41587-023-01688-w)). After the class
filter it drops taxa with no reads in the samples left and turns each sample's percentages
into log10 proportions (pseudocount 1e-6;
[From table to features](../workflow/data-preparation.md)). Each of the four categories left
is found in at least five datasets.

For each of the three outer folds, TabFlux selects taxa and tunes the random forest on the
other two (the training part), fits TabPFN with its one fixed setting, and predicts the
held-out datasets; these out-of-fold predictions give the scores. Then SHAP values (how far
each taxon moves a sample's predicted class probability;
[Explaining a model](../workflow/importance.md)) explain the final model (fitted on all 891
samples) of the learner with the highest balanced accuracy (on a tie, the lower log-loss).

**Table 2.** The three outer folds of the cFMD demo (cFMD v1.3.2, SGB), TabFlux 1.7.0. Whole
datasets move together, so the folds differ in size and class mix, and each fold's score in
`lodo_metrics.csv` measures a different mix.

| fold | datasets held out | training samples | test samples | test samples: dairy / fermented_meat / fruits_and_vegetables / meat |
|---:|---|---:|---:|---|
| 1 | AlvarezOrdonezA_xxxx, DeFilippisF_xxxx, FerrocinoI_2018, GuronKPG_2019, LeonardSR_2015, QuekJJ_2025 | 493 | 398 | 157 / 103 / 84 / 54 |
| 2 | BandlaA_2020, FranciosaI_2021, IndioV_2024, LeechJ_xxxx, MASTER_WP4_UNINA_1, QuigleyL_2016 | 727 | 164 | 99 / 42 / 23 / 0 |
| 3 | CM_UNINA_FFOOD, FlintA_2023, LeechJ_2020, LeonardSR_2016, ParkJW_2025, SequinoG_2024_b | 562 | 329 | 191 / 9 / 52 / 77 |

!!! warning "A demonstration of the machinery, not a result"

    Four categories over 891 samples, half of them dairy, settle nothing. The real analysis
    is the [case study](../cfmd/index.md): 57 datasets, 3,680 samples, seven categories, five
    outer folds ([its run time](../cfmd/results.md#what-the-run-cost)).

Then `out/` holds the report `tabflux_demo_sgb.html`, the run folder
`<date>_TabFlux_demo_target_category_tax_sgb_saved_learners/`, a `*_multi_tax_results/`
folder and the cFMD download in `cfmd_cache/`
([what each holds](../reference/output.md#where-a-run-writes)). Read the HTML report first.

**Table 3.** Seven of the 18 files in the run folder's `metrics/`, and how to read them
([all files](../reference/output.md#the-run-folder)).

| file | what it answers | how to read the values |
|---|---|---|
| `benchmark_metrics.csv` | each learner's score, averaged over the outer folds (the headline) | balanced accuracy 0–1, higher is better, chance 0.250 here; log-loss 0 for perfect probabilities, lower is better; accuracy is inflated by dairy. Two-class targets add precision, recall, specificity, F1, AUC and PR-AUC |
| `benchmark_metrics_spread.csv` | how much that average hides | mean and SD over the folds, with the number of folds |
| `oof_metrics.csv` | the same scores over all out-of-fold predictions at once | accuracy, balanced accuracy and log-loss of the 891 pooled predictions; not the fold average, as folds differ in size and class mix |
| `lodo_metrics.csv` | how each outer fold scored, and which datasets it held out | one row per learner and held-out group (a dataset under `outer: lodo`, a fold's datasets under `outer: cv`): held-out datasets, test samples, samples per class |
| `per_class_recall_oof.csv` | which categories a learner gets right, and what it confuses them with | recall per class, 0–1, pooled out-of-fold; the last row, `mean (pooled balanced accuracy)`, is the value in `oof_metrics.csv` |
| `oof_predictions.csv` | every sample's out-of-fold prediction | per sample and learner: true and predicted class, class probabilities, whether they match |
| `shap_importance.csv` | which taxa the best learner's final model relies on | mean absolute SHAP value per taxon, in probability units (0.05 = five percentage points); the direction is in `shap_class_contributions.csv` |

In the console, a long step can stay quiet for minutes between its
`== Step 14_benchmark started` and `== Step 14_benchmark finished (…)` lines
([How a run flows](../workflow/structure.md#how-a-run-flows)).

## Smaller and faster

**Table 4.** Where each demo's time goes, and the setting that shortens each part. Wall clock
per group of steps, from the `== Step NN finished` lines (the report: its files' write times),
in the runs of Table 1: cFMD demo (cFMD v1.3.2, SGB; download cached) and amplicon demo
(PRJNA562911, genus), TabFlux 1.7.0. Table 1's totals add the container start and the
wrapper's work.

| steps | cFMD demo | amplicon demo | setting that shortens it, and what that costs |
|---|---:|---:|---|
| 01–12: read, normalise, select taxa | 42 s | 20 s | cFMD only: fewer `input.cfmd.datasets` (fewer samples and classes) |
| 13 Train models: the final models | 57 s | 2.4 min | `methods.pick`: fewer learners |
| 14 Benchmark: selection, tuning and scoring in each outer fold | 4.5 min | 21.0 min | `evaluation.nested: false` (biased scores, below); fewer outer folds, e.g. `outer: cv` with `outer_folds: 3` in the amplicon demo (no score per field); `methods.pick` |
| 15–18 | under 1 s | under 1 s | - |
| 19 Feature Importance (SHAP) | 28 s | 7.1 min | `importance.method: "none"` (no taxon ranking); smaller `importance.shap_max_rows` and `tabpfn_shap_max_rows` (a noisier ranking) |
| the report (Quarto) | about 10 s | about 8 s | - |

For a cheaper cFMD run with fewer datasets, copy `config_cfmd_demo.yaml` to `my_config.yaml`
(from a clone, or with
`docker run --rm ghcr.io/ilivius/tabflux:1.8.0 cat config_cfmd_demo.yaml > my_config.yaml`)
and change three entries:

```yaml
dataset:
  version: "demo_small"   # a run folder of its own, apart from the full demo's
input:
  cfmd:
    datasets: [AlvarezOrdonezA_xxxx, DeFilippisF_xxxx, SequinoG_2024_b]
importance:
  method: "none"
```

The three datasets give 346 samples in three categories (dairy 157, meat 102, fermented_meat
87), each in two datasets, so every fold can learn every class it is scored on (a class in one
dataset only is reported as untrainable in the fold that holds it out).
`evaluation.nested: false` is cheaper again: selection and tuning run once on all training
data instead of inside every fold, which biases the scores, usually upwards
([Varma and Simon 2006](https://doi.org/10.1186/1471-2105-7-91);
[Nested, or not](../workflow/evaluation.md#3-nested-or-not)).

Mount your copy into `/work` and name it on the command line (its `output.dir` stays
`"/work/out"`):

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  -v "$PWD/my_config.yaml:/work/my_config.yaml:ro" \
  ghcr.io/ilivius/tabflux:1.8.0 Rscript scripts/run_multi_tax_levels.R my_config.yaml
```

!!! tip "Give every run its own `dataset.version`"

    The run folder is named by run date, `dataset.id`, `dataset.version`, target and level.
    A run with the same name reuses the tuning and fold predictions saved there, so an
    interrupted run resumes (on a later day, set `output.run_date` to the folder's date).
    After a change to the input files or most data settings it stops and asks for a new
    version; after a change to a setting it does not check, such as `methods.pick` or
    `preprocessing.fast_tuning`, it reuses what is saved without a word
    ([What a rerun reuses](../reference/output.md#what-a-rerun-reuses)).

## The amplicon demo

The amplicon demo reads [MetaFlux](https://github.com/iLivius/MetaFlux) v2.7.0 output
([Antonielli 2026](https://doi.org/10.5281/zenodo.24714663)) for the field pea plants, with
and without root rot, of nine commercial fields
([Hossain et al. 2021](https://doi.org/10.1007/s11104-020-04779-8)). Every field holds both
classes, so `evaluation.outer: lodo` holds each field out once: the model is scored on plants
from a field it has never seen.

The tables ship in `tests/data/metaflux_PRJNA562911/` with a README on source and caveats.
TabFlux reads MetaFlux's count table as it is
(`input.asv_path`; [single-file layout](your-data.md#legacy-single-file-layout)) and sums the
ASVs to genera: 13,457 of the 26,835 ASVs have a genus name, carrying 60.7 % of the reads
([why the share varies](your-data.md#how-features-are-named)). The wrapper's first console
line, `Features named per level: genus 13457 of 26835`, gives that count before any step runs
([A taxonomic level stops](../troubleshooting.md#a-taxonomic-level-stops)). With 144 samples,
`preprocessing.fast_tuning: true` is switched off (it needs at least 500 samples
and 25 features; [Tuning](../workflow/learners.md#tuning)), as the report says under Define
Task. No config needs mounting:

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  ghcr.io/ilivius/tabflux:1.8.0 Rscript scripts/run_multi_tax_levels.R config_metaflux_demo.yaml
```

How each field scored: the per-field figure under
[What gets reported](../workflow/evaluation.md#what-gets-reported).

## Running on your own data

Put the three files in `input/` and edit `config.yaml`, the template in the repository
([your own data](your-data.md)).

**Container.** Relative config paths resolve against `/work`: mount `input/` and the config
there, and set `output.dir: "/work/out"`. Left empty, the run stops at once with `--user` (the
image's `/work` is not writable for you); without `--user`, it writes inside the container,
and `--rm` deletes the results:

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  -v "$PWD/input:/work/input:ro" -v "$PWD/config.yaml:/work/config.yaml:ro" \
  ghcr.io/ilivius/tabflux:1.8.0 Rscript scripts/run_multi_tax_levels.R config.yaml
```

**Workstation** ([conda route](installation.md#conda)).

**Table 5.** Four ways to run on a workstation, and what each writes.

| how | command | output |
|---|---|---|
| every level | `Rscript scripts/run_multi_tax_levels.R` | one `tabflux_<version>_<level>.html` report per level and its run folder in `output.dir` (the project root when empty), plus the stacked `*_multi_tax_results/` |
| one level | the same command, with a single level in `dataset.tax_level` | the same, for that level |
| report only | `TABFLUX_RUN_DIR="<full path of the run folder>" quarto render analysis/tabflux.qmd` ([rebuild the report](interactive.md#rebuild-the-report)) | `analysis/tabflux.html`, from what that run saved; nothing is recomputed |
| step by step | the 19 files of `scripts/steps/` in order, in one R session of an editor with the `tabflux-r` environment ([step by step](interactive.md#rstudio-rstudio-server-positron)) | objects in R and the run folder; no report |

**Check before a long run.** The levels run one after another, so a problem in the last one
can show up only after hours of training. To test the config and your files first, add
`--check` to the wrapper's command, in the container or on a workstation:

```bash
Rscript scripts/run_multi_tax_levels.R config.yaml --check
```

The check runs steps 01 to 10 of every level on your files, all that comes before the first
model, and ends with `Check passed` or with the message on which the run would stop
([Troubleshooting](../troubleshooting.md#the-run-stops-at-the-start)). The amplicon demo's
check takes 15 s. The steps write into a temporary folder: the results of earlier runs stay
as they are. cFMD downloads go into their cache, where the run finds them.
Not tested: the training and all that follows it (steps 11 to 19), its memory and time, and
the report. Of an [external test set](your-data.md#the-external-test-set) the check tests
only that the files exist: step 18 is the first to read them.

To run the steps by hand on the image's software, use VS Code's dev container
([step by step](interactive.md#vs-code-in-the-container)).

## References

1. Antonielli L (2026). MetaFlux: a unified short-read multi-marker amplicon and shotgun
   taxonomic profiling workflow, v2.7.0. *Zenodo*.
   <https://doi.org/10.5281/zenodo.24714663>
2. Blanco-Míguez A, Beghini F, Cumbo F, et al. (2023). Extending and improving metagenomic
   taxonomic profiling with uncharacterized species using MetaPhlAn 4. *Nature
   Biotechnology* 41:1633–1644. <https://doi.org/10.1038/s41587-023-01688-w>
3. Carlino N, Blanco-Míguez A, Punčochář M, et al. (2024). Unexplored microbial diversity
   from 2,500 food metagenomes and links with the human microbiome. *Cell*
   187(20):5775–5795. <https://doi.org/10.1016/j.cell.2024.07.039>
4. Hollmann N, Müller S, Purucker L, et al. (2025). Accurate predictions on small data with
   a tabular foundation model. *Nature* 637:319–326.
   <https://doi.org/10.1038/s41586-024-08328-6>
5. Hossain Z, Hubbard M, Gan Y, Bainard LD (2021). Root rot alters the root-associated
   microbiome of field pea in commercial crop production systems. *Plant and Soil*
   460:593–607. <https://doi.org/10.1007/s11104-020-04779-8>
6. Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model
   selection. *BMC Bioinformatics* 7:91. <https://doi.org/10.1186/1471-2105-7-91>
7. Wirbel J, Zych K, Essex M, et al. (2021). Microbiome meta-analysis and cross-disease
   comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology* 22:93.
   <https://doi.org/10.1186/s13059-021-02306-1>
