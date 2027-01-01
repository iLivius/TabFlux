# The interview for a run config

Read only the header line of the metadata and, for the columns the user names, the counts per value. Ask in this order: which column holds the classes (dataset.target); whether samples come from several studies, sites, fields, batches or repeated subjects (dataset.group; if none, set group to "" and evaluation.outer to cv, and say that the score is too good if this is wrong); which class is positive when there are two; which levels; which learners (tabpfn needs a GPU, a licence and an 876 MB download; [ranger] is the cheap first run). Leave seed, nested, prior_correction and smote alone unless the user asks.

The counts come from the metadata file alone. TabFlux then drops samples without a class or without counts, and classes with fewer samples than `preprocessing.min_samples_per_class` (5), so a run can have fewer.

## The questions

| # | Question | Key | What to propose |
|---:|---|---|---|
| 1 | Which column holds the classes? | `dataset.target` | the column name exactly as in the header, upper and lower case included. At least two classes must be left after the class filter. Samples without a class are dropped |
| 2 | Do the samples come from several studies, sites, fields or batches, or are there several samples of one subject? | `dataset.group`, `evaluation.outer` | the column that says so, and the design below. Every sample needs a value in it. Without such a column: `group: ""` and `outer: "cv"` |
| 3 | With two classes: which one is the positive one, such as the diseased samples? Recall, precision and specificity refer to it | `dataset.positive_class` | that class exactly as in the metadata, in quotes. `""` takes the smaller class. With more than two classes leave it empty |
| 4 | Which taxonomic levels? | `dataset.tax_level`, `importance.levels` | `genus`, as in the amplicon demo, is a good start for 16S: few of its reads have a species name. Each level in the list is a full run of its own, so time and disk grow with it. `asv` for single sequences, which rarely compare between studies. `SGB` only for MetaPhlAn profiles, such as cFMD. Set `importance.levels` to the same levels, or `[]` |
| 5 | Which learners? | `methods.pick` | `[ranger]` (random forest) for a cheap first run. `[tabpfn, ranger]` as in the template when there is a GPU and the licence. `mlp` and `tabpfn` cannot be in one config |
| 6 | How many cores may the run use? | `execution.num_threads` | a number the user names. `auto` takes every core. More cores need more memory: step 19 (SHAP) can start one worker per core, and 16 of them, about 0.65 GB each, took the amplicon demo with `ranger` alone to 11.7 GB. On a machine with little memory propose fewer cores. Leave `execution.num_jobs: auto`; fewer jobs need less memory in steps 13 and 14 |
| 7 | Where do the results go, and what is this run called? | `output.dir`, `dataset.version`, `dataset.id` | a new folder for each run, and a short label of letters, digits, `.`, `_` and `-`, in quotes |

Also ask whether there is a second data set that is only to be tested (`input.test_counts_path`, `input.test_meta_path` and, at a rank such as genus, `input.test_taxa_path`): `docs/getting-started/your-data.md`, The external test set.

## The design: dataset.group with evaluation.outer

The folds must copy how the model will meet new samples (`docs/workflow/grouping.md`).

| What the counts show | Propose | Why |
|---|---|---|
| no grouping column, samples of one population | `group: ""`, `outer: "cv"` | random folds. Say that the score is too good if samples of one study or subject end up on both sides |
| a few groups, and each holds every class | `outer: "lodo"`, the template's value | each group is left out once, and training is repeated once per group |
| many groups, repeated subjects, or groups with one class only | `outer: "cv"` with few `outer_folds`, such as 5 | whole groups still stay together, but each test part holds several groups and classes. A left-out group with one class would test only that class |
| a class that is found in one or two groups only | tell the user before anything is written | some training parts would lack this class, and a run can stop in step 10. Ways on: add groups that carry the class, or merge or drop the class |
| one group only | `group: ""`, `outer: "cv"` | a grouped design needs at least two groups, and with `nested: true` at least three |

## Data from cFMD

- `input.source: "cfmd"`, `dataset.target: "category"` (or `type`, `subtype`, `country`), `dataset.group: "dataset"`, `dataset.tax_level: "SGB"`.
- `evaluation.outer: "cv"` with 3 to 5 folds, as in the two cFMD configs: most datasets hold a single category.
- `input.cfmd.datasets`: `[]` takes all 107; a list of names takes only these.
- `input.cfmd.cache_dir`: a folder on this machine, outside `output.dir`. The `input` paths of the user's own tables are `""`.

## Offer a cheap run first

One level, `pick: [ranger]`, `importance.method: "none"`, `preprocessing.samples_to_keep: 0.3`, and its own `dataset.version` and `output.dir`. It shows in little time whether the tables and the design work. Its scores are not results.

## Leave alone unless the user asks

| Key | Why |
|---|---|
| `execution.seed` | another seed moves samples between folds. Trying seeds until the score looks good is not a result |
| `evaluation.nested` | `true` repeats selection and tuning inside every fold. With `false` the scores are too good |
| `evaluation.prior_correction` | `true` corrects the predicted class for the class sizes, so that small classes are not ignored |
| `preprocessing.smote` | class balancing. Together with `prior_correction: true` a named method stops the run |
| `preprocessing.learner_fallback` | `false` stops a run whose learner fails. With `true` a stand-in that ignores the taxa answers instead |
| `input.cfmd.ref`, `repo`, `data_path` | the release is fixed on purpose: taxon names change between releases |
| everything else the user did not mention | the template's comments give the reasons. Keep its values |

Sources: `config.yaml`, `docs/reference/configuration.md`, `docs/getting-started/your-data.md` (Table 6), `docs/workflow/grouping.md`.
