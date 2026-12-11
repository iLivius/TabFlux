# From table to features

What happens to the counts between the input files and the first model.

## Aggregation to a taxonomic level

Counts are summed into taxon counts at the level named in `dataset.tax_level`:
`phylum`, `class`, `order`, `family`, `genus`, `species`, or `asv` for no aggregation,
where the features are the sequence-hashed ASV ids. MetaPhlAn profiles add `SGB`, the
species-level genome bins the profiler reports, again without aggregation. Each level is
modelled independently; the wrapper runs the list and stacks the results.

Placeholder labels ("uncultured", "unassigned", a bare rank prefix) are treated as
unassigned and their reads dropped at that level, with the lost fraction printed in the
report. Species are formed as *Genus epithet*, or kept as written when the input already
gives the whole name. Taxonomy strings with rank prefixes (`g__`, `s__` …) are read by
prefix, so databases with extra ranks above the genus (SILVA 144, PR2) are read correctly.

!!! note "Why not model ASVs across studies"

    ASVs are comparable between datasets only through their sequences, and only within
    one amplicon region. In a multi-study compilation most ASVs occur in a single study,
    so ASV-level features cannot support a cross-study claim. The price is paid at
    species level, which keeps only a small share of the reads.

## Depth normalisation

Library size varies between samples and systematically between studies; a model trained
on raw counts learns sequencing depth instead of biology. `preprocessing.normalization`
picks the transform:

| value | meaning |
|---|---|
| `tss_log` *(default)* | log10(relative abundance + `pseudocount`) |
| `tss` | relative abundance: count / the sample's total (see below for which total) |
| `tss_clr` | centred log-ratio on the relative abundances |
| `none` | raw counts |

Every transform is computed per sample; nothing is fitted on the training data, so the
identical function applies to the external test set and to any future sample. Relative
abundance always comes first: dividing by the sample total removes depth, and only then
are logs taken. There is no plain `clr` option: a log-ratio on sparse counts leaves most
of the depth effect in the zeros. The settings and the full pre-selection feature
space are saved next to the models (`normalization.json`, `reference_features.csv`), so
new data can be aligned later.

### Which total: `preprocessing.relative_to`

Relative abundance is a taxon's reads divided by a total, and after aggregation to a
rank there are two candidates. `level` *(default)* divides by the sample's reads at the
modelled level: only the reads named at that rank, so the proportions sum to 1.
`all_reads` divides by every read of the sample, also those the reference could not name
at that rank; the proportions then sum to the share of reads kept. At ASV or SGB level
no read is dropped and the two give the same numbers.

The choice matters when the share of unnamed reads differs between samples. In the
[amplicon demo](../getting-started/quick-start.md#the-amplicon-demo)
(`config_metaflux_demo.yaml`), a healthy root kept 457 of its 52,176 reads at genus
level (the abundant root symbiont has no genus name) and a diseased root 43,361 of
60,043. Both carry the same amount of *Variovorax*, 0.07 % of all reads; under `level`
it is 8.1 % of the healthy root and 0.09 % of the diseased one, a 90-fold difference
made by the divisor alone. `level` stays the default because TabFlux usually combines
studies whose reference databases name different shares of reads: dividing by all reads
would let that difference reach every feature as a study signal. The report prints the
share of reads kept across samples (lowest, median, highest) and its median per class,
so a class-dependent loss is visible either way. With `tss_clr` the choice hardly
matters: the log-ratio removes each sample's own scale.

## Class filter and subsampling

Classes with fewer than `preprocessing.min_samples_per_class` samples are dropped before
anything is fitted, and no message names them: the report lists the classes in step 05
(Import Data), before the filter, and the class sizes in step 06 (Preprocess Data),
after it. `samples_to_keep < 1` keeps a random fraction of each class and exists for
quick test runs only.

## Filtering and feature selection

Two mechanisms, and the second replaces the first.

**Filtering** (`preprocessing.filtering`) is a cheap filter inside every learner's
preprocessing graph: constant-feature removal with `minimal` (the default), plus
variance and correlation filters with `varcor` or an information-gain filter with
`infogain`; `false` removes all of these and the z-score scaling after them. It is
ignored while `selecting: true`, when [step 10](structure.md#the-19-steps) (Prepare
Modeling Inputs) forces `"minimal"`; the report says so when another value was set.

**Selection** (`preprocessing.selecting: true`) runs on the training data alone, and
with `nested: true` again inside every outer fold:

1. an information-gain filter reduces the features to a budget — the largest of 500,
   five times the sample size, and 1% of the taxa — capped at 2,500;
2. recursive feature elimination, driven by a random forest's impurity importance, steps
   down a ladder of subset sizes, scoring each by cross-validation on balanced accuracy
   (five folds, or fewer where the number of groups — the rarest class when there is no
   grouping — cannot carry five);
3. the one-standard-error rule stops at the smallest subset whose score is within one
   standard error of the best.

The kept taxa go to `metrics/selected_features.csv`. With ten training samples or fewer,
an ensemble mode (four learners, fifty repetitions) replaces the single forest; it is
far more expensive.

## Class balancing

`preprocessing.smote` controls class balancing inside the learner graph, so it happens
after the split and never touches test data. One gate governs every setting: nothing is
resampled unless the majority/minority ratio exceeds `smote_imbalance_threshold` **and**
every class has at least `min_samples_per_class` samples. A named method chooses *how* to
balance, not *whether* to.

With `evaluation.prior_correction: true` (the default), `""` resolves to `none`. An
explicit method that the imbalance gate would apply stops the run: the
[decision rule](evaluation.md#which-category-is-predicted) already corrects for the class
frequencies, and the two together over-predict the small classes. The table applies
with `prior_correction: false`.

| value | meaning |
|---|---|
| `""` *(default)* | `none` under the default decision rule; otherwise `smote` on two classes, `balance` on more |
| `none` | never balance |
| `smote` | interpolate new minority samples anywhere in the minority class |
| `blsmote` | the same, only near the boundary with the majority; stops the run where it would balance (below) |
| `adasyn` | the same, concentrated where the minority class is sparsest |
| `balance` | `classbalancing`: copy rows until every class matches the largest |

The report prints the method actually used, as `Final SMOTE decision`.

`smote` and `adasyn` make each new sample between a minority sample and one of its K
nearest minority neighbours, so they need K + 1 minority samples in the training part
they balance. The tuning tries K from 2 to at most 5, capped by the smallest class of the
whole training data, but the training part of a fold can keep fewer, most often with
`dataset.group` set. In such a fit K is lowered to one less than the minority samples
there, and a training part with a single one (`adasyn`: two or fewer) is left
unbalanced. A note in the report names the learner and the folds. `adasyn` still stops
the run (`missing value where TRUE/FALSE needed`), with any K, where no minority sample
has a majority one among its K nearest neighbours, as can happen when the few minority
samples lie close together (for example, in one group); `preprocessing.learner_fallback:
true` lets the majority-class stand-in answer for such a fit.

!!! warning "SMOTE is binary only"

    The SMOTE family interpolates towards one minority class. On a multi-class target it
    closes the biggest gap and leaves the small classes as they were. `smote`, `blsmote`
    and `adasyn` are therefore replaced by `balance` on such a target, and `""` picks
    `balance` there to begin with.

    `balance` duplicates rows, so closing a wide gap means copying the smallest class
    many times over. Where the majority dominates — dairy is two thirds of the samples in
    `config_cfmd_category.yaml` — `none` with the default decision rule, scored on
    balanced accuracy, which weights every class equally, is the better answer.

!!! warning "`blsmote` stops the run"

    Its balancing, Borderline-SMOTE (smotefamily), makes new samples only from the minority
    samples near the border with the majority class, and stops with
    `K cannot exceed the size of DANGER` whenever a training part has K or fewer of them.
    That depends on the data, on the fold and on the settings the tuning tries, so it
    cannot be ruled out before a run. Step 10 (Prepare Modeling Inputs) therefore stops a
    run in which `blsmote` would balance, before feature selection and tuning, and names
    `smote`, `adasyn` and `balance` instead. On more than two classes `blsmote` is replaced
    by `balance`, as above, and where the gate keeps balancing off it means `none`.
