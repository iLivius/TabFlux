# From table to features

**What this page covers.** What happens to the counts between the input files and the
first model: aggregation to a taxonomic level (step 05), the sample, class and taxon
filters (06), depth normalisation (08), feature selection and the filters in front of
each learner (10, 11), class balancing (10), and the ordinations drawn before any model
(07, 12). How the samples are split into folds is on [Evaluation design](evaluation.md).

**The problem.** A taxon count table is not yet a feature table. Read numbers differ
between samples and between studies (amplicon demo: 359 to 60,774 reads with a genus
name per sample), and the counts are compositional: only the ratios between taxa carry
information ([Gloor et al. 2017](https://doi.org/10.3389/fmicb.2017.02224)). A step that
uses the class labels, such as choosing taxa or rebalancing classes, makes the scores
optimistic if it has seen the samples it is scored on
([Ambroise and McLachlan 2002](https://doi.org/10.1073/pnas.102102699)).

**How TabFlux handles it.** Steps that need only the sample itself run once, before any
split, and treat test and future samples alike:
[aggregation](#aggregation-to-a-taxonomic-level) and a
[per-sample normalisation](#depth-normalisation) (Figure 1, left). Steps that learn from
the samples are fitted on training samples only, and again inside every outer fold of a
nested run: [feature selection](#filtering-and-feature-selection), and the filters,
scaling and [class balancing](#class-balancing) of each learner's graph (Figure 1,
right). Table 1 follows the three public runs through these steps.

<figure markdown="span">
  ![Diagram in two bands: left, done once per sample before any split; right, learned inside every outer fold and for the final model.](../assets/diagrams/table-to-features.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. From count table to model input. Left (grey): done once per sample, before step 09 draws the outer folds; an external test set goes through the same operations (step 18). Right (green): learned from training samples, in every outer fold and once for the final model (violet). * marks the parts that run only with some settings (Table 6, Class balancing). Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0: the prefilter passes 720 of the 906 genera on, the final model keeps 100, each outer fold 10–150 of its 640. Only the right band learns from other samples, never from a fold's held-out ones.</figcaption>
</figure>

An ASV (amplicon sequence variant) is one exact sequence; an SGB (species-level genome
bin) is the species unit of the MetaPhlAn profiler.

**Table 1.** The three public runs through the steps of this page: Amplicon demo
(PRJNA562911, genus), cFMD demo and cFMD case study (cFMD v1.3.2, SGB), TabFlux 1.7.0
(`config_metaflux_demo.yaml`, `config_cfmd_demo.yaml`, `config_cfmd_category.yaml`).

| step | amplicon demo (genus) | cFMD demo (SGB) | cFMD case study (SGB) |
|---|---|---|---|
| features in the input | 26,835 ASVs | 4,494 taxa (SGBs plus a few eukaryotes with `EUK` ids) | 7,847 taxa |
| samples, classes in the input | 144, 2 | 1,020, 12 | 3,886, 15 |
| features at the modelled level (05) | 906 genera, from the 13,457 ASVs with a genus name | 4,494 (no aggregation) | 7,847 (no aggregation) |
| share of reads kept (05) | 60.7 %; per sample 0.5 % / 65.1 % / 92.6 % | all | all |
| samples, classes after the class filter (06) | 144, 2 (72 / 72; minimum 10) | 891, 4 (minimum 50) | 3,680, 7 (minimum 50) |
| taxa with reads in the kept samples (06) | 906 | 3,953 | 7,285 |
| reads per sample at the level, min / median / max (08) | 359 / 36,851 / 60,774 | 100 (profiles in per cent) | 100 (profiles in per cent) |
| taxa passed to RFE by the prefilter (11) | 720 of 906 | 2,500 of 3,953 | 2,500 of 7,285 |
| of them with information gain above 0 (11) | 59 | 1,016 | 1,944 |
| taxa selected for the final model (11) | 100 | 15 | 175 |
| selection CV balanced accuracy (11) | 0.863 | 0.881 | 0.631 |
| largest : smallest training class (10) | 1 : 1 | 3.4 : 1 | 32.9 : 1 |
| class balancing (10) | none, as configured | none, as configured | none, as configured |

Columns: share of reads kept = reads named at the level ÷ all reads, for the whole
table, then the lowest / median / highest sample. RFE: recursive feature elimination.
Selection CV balanced accuracy: used only to choose the number of taxa, and optimistic
([below](#filtering-and-feature-selection)); chance is 1/2 = 0.500, 1/4 = 0.250 and
1/7 = 0.143.

## Aggregation to a taxonomic level

**Table 2.** The values of `dataset.tax_level` (a list models each level on its own):
what one feature is and which reads are dropped.

| value | one feature is | reads dropped |
|---|---|---|
| `phylum`, `class`, `order`, `family`, `genus` | the summed counts of all ASVs named the same at that rank | those not named at that rank, placeholders included; the report prints the share kept |
| `species` | a species ([naming](../getting-started/your-data.md#how-features-are-named)); needs a genus | usually most: short 16S reads rarely resolve species ([Johnson et al. 2019](https://doi.org/10.1038/s41467-019-13036-1)) |
| `asv`, or empty | one ASV: named by a hash of its sequence when sequences are available, otherwise by its input ID, which holds only within that dataset (the report warns) | none |
| `SGB` | one MetaPhlAn species-level genome bin ([Blanco-Míguez et al. 2023](https://doi.org/10.1038/s41587-023-01688-w)) | none |

A rank is read by its prefix (`g__` …) or, without prefixes, by its position;
placeholders such as `g__uncultured` or a bare `g__` count as unnamed. The rules and the
full placeholder list are on
[Your own data](../getting-started/your-data.md#how-features-are-named).

Step 05 (Import Data) prints what aggregation kept, in the amplicon demo
`13457 of 26835 features assigned; 60.7% of reads retained`, and the median share kept
per class (71.6 % Diseased, 61.3 % Healthy). 186 genus names of the demo are not valid R
column names (`1959-1` becomes `X1959.1`); `feature_name_map.csv` keeps both
([Output files](../reference/output.md#the-run-folder)).

## Class filter and subsampling

Step 06 (Preprocess Data) first drops samples with no reads at the modelled level (a
note names up to ten), then classes with fewer than `preprocessing.min_samples_per_class`
samples, each named with its size. The cFMD demo keeps the 4 of its 12 categories with at
least 50 samples and drops 8, from fermented_legumes (2 samples) to fermented_grains
(35): 1,020 samples become 891
([Quick start](../getting-started/quick-start.md#the-two-demos-at-a-glance) lists the
four). The filter counts all samples, before the split: it decides which classes are
modelled, not how. `min_samples_per_class` also gates [class balancing](#class-balancing).

`samples_to_keep` below 1 (quick test runs only) keeps a random fraction of each class,
at least `min_samples_per_class` samples each, so the classes stay those of the full run.
Taxa with no reads in the kept samples are then dropped, with a note (cFMD demo: 541 of
4,494; case study: 562 of 7,847). `feat_to_keep` below 1 keeps that fraction of the taxa,
the most abundant by summed relative abundance
(`After feature cap: kept N of M features`); the run stops if this leaves a sample
without reads.

## A first look: step 07

Step 07 (Inspect Data) draws the samples before any model, to show whether the classes
separate at all; it feeds no model. It uses the taxa present in at least 5 % of the
samples (`visualization.prevalence_threshold`) and, above 10,000 samples, a random 1,000.
Zeros are replaced by the count-zero multiplicative method
([Martín-Fernández et al. 2015](https://doi.org/10.1177/1471082X14535524), in the
zCompositions package of
[Palarea-Albaladejo and Martín-Fernández 2015](https://doi.org/10.1016/j.chemolab.2015.02.019)),
and the counts become CLR values (centred log-ratio: each taxon's log count minus the
sample's mean log count; [Aitchison 1982](https://doi.org/10.1111/j.2517-6161.1982.tb01195.x)).
The step draws a PCA on the scaled CLR values and a t-SNE map with perplexity min(30,
(n - 1) / 3, rounded down) for n samples
([van der Maaten and Hinton 2008](https://jmlr.org/papers/v9/vandermaaten08a.html)).
Step 12 redraws the plots on the selected taxa (Figure 4);
[Run it step by step](../getting-started/interactive.md#figures-each-step-draws) lists
every figure.

<figure markdown="span">
  ![PCA scatter of the 144 samples on CLR-transformed genus counts, coloured by class; diseased and healthy samples are mixed.](../assets/figures/amplicon_pca_clr.png){ width="720" loading=lazy }
  <figcaption>Figure 2. PCA of the 144 samples on CLR-transformed genus abundances (genera present in at least 5 % of samples). Each point is a sample: Diseased dark purple, Healthy yellow. PC1 explains 17 % and PC2 9.5 % of the variance. Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0, report section Inspect Data. The classes overlap: the main axes of variation do not follow root health.</figcaption>
</figure>

## Depth normalisation

Library size varies between samples and systematically between studies; a model trained
on raw counts learns sequencing depth instead of biology
([Weiss et al. 2017](https://doi.org/10.1186/s40168-017-0237-y);
[McMurdie and Holmes 2014](https://doi.org/10.1371/journal.pcbi.1003531)).
`preprocessing.normalization` picks the transform. Each transform works on one sample at
a time and fits nothing, so it applies unchanged to test and future samples.

**Table 3.** The values of `preprocessing.normalization`: what the model sees for each
sample, and the value an absent taxon gets.

| value | what the model sees, per sample | an absent taxon becomes |
|---|---|---|
| `tss_log` (default) | log10(share + pseudocount); pseudocount 1e-6 by default | -6 |
| `tss` | the share, 0 to 1 | 0 |
| `tss_clr` | ln(share + pseudocount) minus the sample's mean of that value over all taxa | a negative value that differs between samples |
| `none` | the input values unchanged: raw counts, or percentages for cFMD input (scaled later by the learner graph, unless `filtering: false` with selection off) | 0 |

Columns: share = the taxon's reads ÷ the total set by
[`relative_to`](#which-total-preprocessingrelative_to). The pseudocount
(`preprocessing.pseudocount`, log methods only) is on the proportion scale and fixed;
step 08 prints it (`Normalization: tss_log (pseudocount 1e-06)`). There is no plain
`clr`: a log-ratio on sparse counts leaves most of the depth effect in the zeros.

**Table 4.** What a `tss_log` value means: the share of the sample's reads and the value
the model sees.

| share of the sample's reads | tss_log value |
|---|---:|
| absent | -6.00 |
| one read in the deepest sample at genus level (60,774 reads) | -4.76 |
| one read in the median sample (36,851) | -4.55 |
| one read in the shallowest sample (359) | -2.55 |
| 0.1 % | -3.00 |
| 1 % | -2.00 |
| 10 % | -1.00 |
| 50 % | -0.30 |

Higher means more abundant; one unit is tenfold. Dividing by the total removes depth from
the values of detected taxa, not from what can be detected: one read is 1/359 of the
shallowest sample at genus level and 1/60,774 of the deepest.

cFMD profiles are percentages that sum to 100 per sample, so dividing by the total only
rescales them; step 08 prints the totals. The settings are saved as `normalization.json`
and the taxa left after step 06 as `reference_features.csv`, to align new data later.

### Which total: `preprocessing.relative_to`

After aggregation to a rank there are two totals. `level` *(default)* divides by the
sample's reads at the modelled level, so the proportions sum to 1; `all_reads` divides by
all its reads, also those not named at that rank, so they sum to the share kept. At ASV
or SGB level both give the same numbers. The choice matters when the share of unnamed
reads differs between samples, as in the
[amplicon demo](../getting-started/quick-start.md#the-amplicon-demo) (Table 5,
Figure 3).

**Table 5.** Two root samples of the amplicon demo with about the same number of
*Variovorax* reads, divided by all reads and by the reads named at genus.

| sample (SRA run) | class, field | reads | reads with a genus name (share kept) | *Variovorax* reads | share of all reads (`all_reads`) | share of genus reads (`level`) |
|---|---|---:|---:|---:|---:|---:|
| SRR10043900 | Healthy, field 8 | 52,176 | 457 (0.9 %) | 37 | 0.071 % | 8.1 % |
| SRR10043893 | Diseased, field 6 | 60,043 | 43,361 (72.2 %) | 40 | 0.067 % | 0.092 % |

The divisor alone puts the two `level` shares 87.8-fold apart: the healthy root's most
abundant ASV, a Rhizobiaceae, has no genus name. To check a value, take the counts from
`tests/data/metaflux_PRJNA562911/asv_table_seqs.txt.gz`: the default `tss_log` gives
log10(37 / 457 + 1e-6) = -1.09 for SRR10043900.

<figure markdown="span">
  ![Two bars to scale: a healthy root with a thin sliver of reads named at genus, a diseased root with most reads named at genus, and the Variovorax shares under each total.](../assets/diagrams/relative-to-example.svg){ width="720" loading=lazy }
  <figcaption>Figure 3. The two roots of Table 5; each bar is all reads of one root, to scale: dark, the reads named at genus (the only ones kept at this level); pale, the reads without a genus name, which only <code>all_reads</code> counts. Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0. The healthy root keeps under 1 % of its reads at genus, so <code>level</code>, the default, makes its Variovorax share 8.1 % against 0.092 % in the diseased root (Table 5).</figcaption>
</figure>

`level` stays the default because studies combined in one run often use reference
databases that name different shares of reads
([Balvočiūtė and Huson 2017](https://doi.org/10.1186/s12864-017-3501-4)); dividing by all
reads would pass that difference to every feature as a study signal. In the demo, depth
after MetaFlux's taxonomy filter varies 2.2-fold (34,458 to 75,450 reads;
`read_tracking.txt`, column `post_taxonomy_filter`) and the reads at genus 169-fold, so
the divisor is the larger effect. Under `tss_clr` the divisor matters as much in sparse
samples: absent taxa keep the fixed pseudocount whatever the divisor, so they set much of
the sample's mean log value, and the centring does not cancel the divisor. The report prints
the share of reads kept (lowest, median, highest, and median per class), so a
class-dependent loss is visible either way.

## Filtering and feature selection

Two mechanisms, filtering and feature selection; the second replaces the first.

**Table 6.** The values of `preprocessing.filtering`: the steps each puts in front of
every learner, and what is tuned with the learner. Robustify (an mlr3pipelines preset)
fills missing values, encodes factors and drops constant columns.

| value | steps in front of every learner | tuned with the learner |
|---|---|---|
| `minimal` (default), `true` | robustify, conversion to numbers, scaling to mean 0 and SD 1 | nothing |
| `varcor` | as `minimal`, plus a variance filter and a Spearman correlation filter | the share of taxa each filter keeps, 0.5–1 |
| `infogain` | as `minimal`, plus an information-gain filter | the share of taxa kept, 0.2–1 |
| `false` | nothing: no robustify, no scaling; the taxa reach the learner as step 08 left them (kknn still scales internally, the SVM does not) | nothing |

Columns: tuned shares are searched on a log scale; grid learners try 5 values per share
and TabPFN 3, each on every inner fold, so `varcor` and `infogain` multiply the tuning
work. With `selecting: true` every value is replaced by `minimal`, and the report of
[step 10](structure.md#the-19-steps) says so.

**Feature selection** (`preprocessing.selecting: true`, the default) is there because
microbiome tables hold far more taxa than samples, most of them absent from most samples
([Knights et al. 2011](https://doi.org/10.1111/j.1574-6976.2010.00251.x)). It uses the
training samples only, and with `evaluation.nested: true` again in every outer fold, on
that fold's training part. Above ten training samples it is recursive feature elimination (RFE) in its
simplest form ([Guyon et al. 2002](https://doi.org/10.1023/A:1012487302797);
[Breiman 2001](https://doi.org/10.1023/A:1010933404324)): a prefilter, one random-forest
ranking, cross-validated scores for shrinking subsets and mlr3fselect's
one-standard-error rule ([Hastie et al. 2009](https://doi.org/10.1007/978-0-387-84858-7)),
as Table 7 details. The tuning uses another, paired form of that rule
([Two measures and one rule](learners.md#two-measures-and-one-rule)). Impurity importance
favours taxa with many distinct values
([Strobl et al. 2007](https://doi.org/10.1186/1471-2105-8-25)); the ensemble mode uses
permutation importance instead.

**Table 7.** The two selection modes, with the values fixed in the code; only
`preprocessing.selecting` is configurable.

| item | simple mode (more than 10 training samples) | ensemble mode (10 or fewer) |
|---|---|---|
| candidates | taxa not constant in the training samples, ranked by information gain (how much the abundance, cut into a few bins, tells about the class), equal gains by variance (highest first), then name; the top goes on: the largest of 500, 5 per training sample and 1 % of these taxa, at most 2,500 (amplicon demo: 720 of 906 for the final model; 640 in each leave-one-field-out fold of 128 samples). Fewer than 2 non-constant taxa: all taxa kept, with a warning | all taxa |
| learners | random forest, impurity importance | decision tree, random forest with permutation importance, linear SVM (two classes only), XGBoost |
| ranking | once, the rank averaged over the cross-validation folds; each smaller subset keeps the top-ranked taxa | again after each step, 20 % of the taxa dropped per step |
| subset sizes | 1, 0.85, 0.70, 0.55, 0.40, 0.30, 0.22 and 0.16 times the candidates, plus 400, 300, 250 … 10; down to 2 when fewer than 99 taxa vary | in 20 % steps, down to 10 (or 2) |
| scoring | balanced accuracy of the corrected decision; up to 5 folds of whole groups with `dataset.group`, class-stratified otherwise; never more folds than groups or than samples of the rarest class, at least 2 | 50 subsamples of 80 %, each with 5-fold cross-validation (4 folds with 5 groups, or a largest class of 5); error rate drives the elimination, balanced accuracy scores each run |
| choice | the smallest subset whose mean score is within one SE of the best; SE = SD of all sizes' mean scores ÷ √(number of sizes) | the same rule in each run; the knee of the estimated Pareto front sets the number of taxa (the median subset size when the front has a single point); an approval vote weighted by run scores picks them |
| seed | `execution.seed` + 1000, reset to + 1007 right after the prefilter, so the taxa in the table do not move later draws | `execution.seed` + 1000 |
| writes | `metrics/selected_features.csv`; `outer_fold_NN/selected_features.csv` in each nested outer fold | the same, plus `feature_selection_stability.csv` (Jaccard overlap of the runs) |
| limit | none | 5 or more groups in a grouped run; without groups, a class with 5 or more training samples; otherwise the run stops |

Corrected decision: the class-prior rule of
[Which category is predicted](evaluation.md#which-category-is-predicted), used when
`evaluation.prior_correction` is on (the default); the ensemble mode keeps the plain rule. With
no more usable taxa than the smallest subset, simple mode keeps them all, with a note.
The messages of both limits are on
[Troubleshooting](../troubleshooting.md#grouped-designs).

Most prefiltered taxa have an information gain of 0: in the amplicon demo 59 of the 720
have a gain above 0, so the variance decides which 661 of the 847 taxa with a gain of 0
enter. Under `tss_log` a taxon present in a few samples only has a high variance (its
values jump between -6 and the log of its share), so among the gain-0 taxa the sporadic
ones come first: the order is the same on every run, but it is not a biological ranking.

The score step 11 prints (amplicon demo: 0.863) only chooses the size and is optimistic,
because the prefilter and the ranking saw all training samples; the estimate comes from
the outer folds ([Nested, or not](evaluation.md#3-nested-or-not)).

<figure markdown="span">
  ![PCA scatter of the same 144 samples on the selected genera; diseased samples gather on the left, many healthy samples on the right.](../assets/figures/amplicon_pca_selected.png){ width="720" loading=lazy }
  <figcaption>Figure 4. PCA of the same 144 samples on the 100 genera (of 906) selected for the final model, on the tss_log values the models see (no CLR), training samples only (here all 144). Dark blue-purple: Diseased; dark red: Healthy (not the colours of Figure 2). PC1 explains 27.8 % and PC2 9.5 % of the variance. Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0, report section Inspect Selected Taxa. The classes separate more clearly than in Figure 2, but the genera were chosen with these labels, so this is no performance estimate (<a href="https://doi.org/10.1073/pnas.102102699">Ambroise and McLachlan 2002</a>).</figcaption>
</figure>

### How much the selection changes the result

Both demos were run a second time with `preprocessing.selecting: false`, all else as
shipped (same outer folds, seeds and machine).

**Table 8.** Fold-mean balanced accuracy and whole-run time with feature selection on
(as shipped) and off; Amplicon demo (PRJNA562911, genus) and cFMD demo (cFMD v1.3.2,
SGB), TabFlux 1.7.0.

| run | learner | balanced accuracy, on | balanced accuracy, off | whole run, on | whole run, off |
|---|---|---:|---:|---:|---:|
| amplicon demo, 9 fields | random forest | 0.799 | 0.799 | 31 min | 2 h 13 min |
| amplicon demo, 9 fields | TabPFN | 0.799 | 0.806 | 31 min | 2 h 13 min |
| cFMD demo, 3 folds | random forest | 0.902 | 0.873 | 7 min | stopped after 4 h |
| cFMD demo, 3 folds | TabPFN | 0.897 | 0.887 | 7 min | stopped after 4 h |

Columns: balanced accuracy is the mean over the outer folds
(`metrics/benchmark_metrics.csv`); higher is better; chance is 1/2 = 0.500 (amplicon)
and 1/4 = 0.250 (cFMD demo). Whole run: wrapper wall-clock time on the same GPU workstation,
container start included; cFMD with the download already cached. Without selection the
cFMD run hit the 4 h limit set for this comparison in step 19 (SHAP on all 3,953 taxa);
steps 01 to 18 had finished, so its scores are complete.

Fold by fold (selection on minus off), the amplicon demo's nine fields differ in balanced
accuracy by +0.000 on average for the random forest (2 fields better, 3 worse, 4 tied)
and -0.007 for TabPFN (2, 3 and 4); single fields move by up to 0.188 and 0.250. The cFMD
demo's three folds differ by +0.028 (random forest; 1 fold better, 2 worse) and +0.010
(TabPFN; 2 better, 1 worse), and log-loss is slightly higher with selection (+0.023 and
+0.044; lower is better). In balanced accuracy on the pooled out-of-fold predictions the
two cFMD learners move in opposite directions (with against without selection: random
forest 0.872 against 0.842, TabPFN 0.846 against 0.872).

Most of the time goes to steps 13, 14 and 19. Without against with selection: in the
amplicon demo, final-model tuning 7.6 against 2.4 min, the outer folds 63.6 against
21.0 min, SHAP 61.4 against 7.1 min; in the cFMD demo, steps 13 and 14 took 8.1 and 18.3 min
against 57 s and 4.5 min, and SHAP 28 s on the 15 selected SGBs.

**Table 9.** How far the taxa kept in the outer folds agree, with selection on; same runs
as Table 8.

| | amplicon demo | cFMD demo |
|---|---:|---:|
| outer folds | 9 | 3 |
| taxa kept per fold | 12, 25, 15, 20, 10, 30, 141, 150, 80 | 20, 40, 12 |
| final model | 100 of 906 | 15 of 3,953 |
| mean Jaccard (range) | 0.34 (0.07–0.75) | 0.38 (0.30–0.46) |
| taxa kept in at least one fold | 173 | 41 |
| in at least half of the folds | 25 | 22 |
| in every fold | 8 | 9 |

Rows: Jaccard index of two folds = taxa both kept ÷ taxa either kept (0 = none shared,
1 = the same list), averaged over all pairs of folds (36 for 9 folds, 3 for 3). Final
model: taxa selected on all training samples, of those left after step 06. At least
half: 5 or more of 9 folds, 2 or more of 3.

The eight genera the amplicon demo kept in every fold are *Aurantibacillus*,
*Emticicia*, *Nannocystis*, *Onobrychidicola*, *Prosthecobacter*, *Sandaracinus*,
*Stenotrophomonas* and *Variovorax*; five of them are among the ten genera of the
per-class SHAP figure ([The per-class figure](importance.md#the-per-class-figure)). The
nine SGBs the cFMD demo kept in every fold belong to *Brochothrix thermosphacta*,
*Lacticaseibacillus paracasei*, *Lactobacillus delbrueckii*, *Lactococcus lactis*,
*Latilactobacillus curvatus*, *Latilactobacillus sakei*, *Leuconostoc carnosum*,
*Staphylococcus xylosus* and *Streptococcus thermophilus*. In both demos every taxon of
the final model was kept in at least one fold. The case study's per-fold counts are in
[Results, Per fold](../cfmd/results.md#per-fold).

The number of taxa kept also moves with the seed. Step 11 run again on its own, on the
same training samples (steps 01 to 10 at the shipped seed 42), with `execution.seed` 42
to 46 kept 100, 50, 50, 115 and 50 genera in the amplicon demo and 15, 40, 12, 200 and 12
taxa in the cFMD demo.

How to read this:

- In these two demos selection showed no measurable cost in balanced accuracy: the
  differences are small against the spread between folds and point both ways. It
  shortens the runs (Table 8) and keeps SHAP feasible on thousands of taxa, so it stays
  on by default.
- The kept set is one of many subsets that predict about equally well: the folds share
  about a third of their taxa, and the size changes with the seed. Use it as a working
  set for prediction, not as a list of biomarkers.
- The taxa kept in every fold are the stable ones, chosen whichever group was left out.
  A taxon kept in one fold, or only in the final model, may stand in for a similar one.
- Outside the ensemble mode (Table 7), TabFlux 1.7.0 does not repeat the selection over
  many subsamples to count how often each taxon is kept; the script below counts it over
  the outer folds of a finished run.

??? example "Count the overlap of the selected taxa in your own run"

    The script prints the numbers of Table 9 for one run folder of a nested run with
    selection on. It needs R with the data.table package, as in the TabFlux image.

    ```r
    # How much do the taxa kept by feature selection agree across the outer folds?
    # Input: one run folder (<run date>_..._saved_learners) of a nested run with
    #   preprocessing.selecting: true. Each outer fold wrote the taxa it kept to
    #   outer_fold_NN/selected_features.csv (one column, "feature");
    #   metrics/selected_features.csv holds the taxa of the final model.
    # Output (printed): taxa kept per fold; the overlap of every pair of folds
    #   (Jaccard index = taxa kept by both / taxa kept by either; 0 = none shared,
    #   1 = the same list); how many taxa were kept in at least one fold, in at
    #   least half of the folds and in every fold, with the names of the last.
    # Usage: Rscript selection_overlap.R <run folder>
    library(data.table)

    args <- commandArgs(trailingOnly = TRUE)
    run_dir <- if (length(args) > 0) args[1] else "."

    # Read the taxa each outer fold kept, one list per fold.
    fold_files <- sort(Sys.glob(file.path(run_dir, "outer_fold_*", "selected_features.csv")))
    if (length(fold_files) < 2) stop("Fewer than two outer_fold_NN/selected_features.csv files in ", run_dir)
    fold_names <- basename(dirname(fold_files))
    kept <- lapply(fold_files, function(f) fread(f)$feature)
    names(kept) <- fold_names

    # 1. How many taxa each fold kept.
    n_kept <- data.table(fold = fold_names, taxa_kept = lengths(kept))
    print(n_kept)

    # 2. Overlap between every pair of folds (Jaccard index).
    fold_pairs <- combn(length(kept), 2)
    jaccard <- apply(fold_pairs, 2, function(p) {
      a <- kept[[p[1]]]
      b <- kept[[p[2]]]
      length(intersect(a, b)) / length(union(a, b))
    })
    cat(sprintf("Pairs of folds: %d; Jaccard mean %.2f (lowest %.2f, highest %.2f)\n",
                length(jaccard), mean(jaccard), min(jaccard), max(jaccard)))

    # 3. In how many folds each taxon was kept.
    n_folds <- length(kept)
    times_kept <- table(unlist(kept))
    cat(sprintf("Taxa kept in at least one fold: %d\n", length(times_kept)))
    cat(sprintf("Taxa kept in at least half of the %d folds: %d\n",
                n_folds, sum(times_kept >= n_folds / 2)))
    cat(sprintf("Taxa kept in every fold: %d\n", sum(times_kept == n_folds)))
    cat("  ", paste(sort(names(times_kept)[times_kept == n_folds]), collapse = ", "), "\n")

    # 4. The final model's taxa (selected once on all training samples).
    final_file <- file.path(run_dir, "metrics", "selected_features.csv")
    if (file.exists(final_file)) {
      final_taxa <- fread(final_file)$feature
      cat(sprintf("Final model: %d taxa; %d of them kept in no outer fold\n",
                  length(final_taxa), sum(!final_taxa %in% names(times_kept))))
    }
    ```

    Save it as `selection_overlap.R` in the folder that holds `out/` and run
    `docker run --rm -v "$PWD:/check:ro" ghcr.io/ilivius/tabflux:1.7.0 Rscript /check/selection_overlap.R /check/out/<run folder>`
    (or `Rscript selection_overlap.R out/<run folder>` where R has data.table). Taxon
    names are printed as in the CSV files; `feature_name_map.csv` maps them back to the
    input names.

## Class balancing

<figure markdown="span">
  ![Flowchart from each value of preprocessing.smote through the imbalance gate and the prior correction to none, a method or a stop; a top panel contrasts rebalancing rows with correcting the decision.](../assets/diagrams/balancing-vs-prior-correction.svg){ width="720" loading=lazy }
  <figcaption>Figure 5. How step 10 decides on class balancing; the report prints the outcome as <code>Final SMOTE decision</code>. Top: the two answers to uneven classes, of which TabFlux uses at most one, with TabPFN's recall pooled over the case study's five outer folds: fermented grains (75 samples, the smallest category) 0.000 without the correction and 0.533 with it, dairy (2,467, the largest) 0.989 and 0.942. Below: the values of <code>preprocessing.smote</code> in three columns (the default <code>""</code>, the named methods, <code>none</code>); dark path: the defaults; red boxes stop the run. cFMD case study (cFMD v1.3.2, SGB), TabFlux 1.7.0. With the defaults no rows are added and the decision rule corrects for the class frequencies.</figcaption>
</figure>

`preprocessing.smote` balances the classes inside the learner graph, after the split, so
test data are never touched; the group role is dropped first. One gate governs every
value: nothing is resampled unless the largest training class divided by the smallest
exceeds `smote_imbalance_threshold` (default 1.5) **and** every class has at least
`min_samples_per_class` samples (default 5). A named method chooses *how* to balance, not
*whether* to.

With `evaluation.prior_correction: true` (the default), `""` resolves to `none`, with a
note, and a named method that the gate would apply stops the run: the
[decision rule](evaluation.md#which-category-is-predicted) already corrects for the class
frequencies, and the two together over-predict the small classes (Figure 5).

**Table 10.** The values of `preprocessing.smote`, once the gate lets balancing run and
`evaluation.prior_correction` is false.

| value | classes | how new training rows are made | tuned with the learner |
|---|---|---|---|
| `""` (default) | any | as `smote` on two classes, `balance` on more | as the method chosen |
| `none` | any | nothing | nothing |
| `smote` | two (more: `balance`) | each minority sample gets `dup_size` new samples on lines to its K nearest minority neighbours ([Chawla et al. 2002](https://doi.org/10.1613/jair.953)) | K; `dup_size` 1–5 |
| `adasyn` | two (more: `balance`) | as many new samples as the gap between the classes, more of them around minority samples with more majority samples among their K nearest neighbours ([He et al. 2008](https://doi.org/10.1109/IJCNN.2008.4633969)) | K |
| `balance` | any | rows of every class drawn with replacement until each class matches the largest | nothing |
| `blsmote` | two; stops the run where it would balance (more: `balance`) | Borderline-SMOTE ([Han et al. 2005](https://doi.org/10.1007/11538059_91)) | not reached |

Columns: tuned settings are searched with the learner's settings in the inner folds. K
runs from 2 to min(5, smallest training class - 2), never below 2. Minority: the smaller
class of a two-class target.

`smote` and `adasyn` need K + 1 minority samples in the training part they balance, and a
fold's training part can keep fewer, most often with `dataset.group` set. K is then
lowered to one less than the minority samples there, and a training part with a single
one (`adasyn`: two or fewer) stays unbalanced, with a note naming the learner and the
folds. `adasyn` can still stop the run with any K, where no minority sample has a
majority one among its K nearest neighbours
([Troubleshooting](../troubleshooting.md#grouped-designs));
`preprocessing.learner_fallback: true` lets the
[majority-class stand-in](learners.md#when-a-fit-or-a-prediction-fails) answer for such a
fit.

Balancing trains on an even class mix, so the small classes get higher probabilities
than their real share: compare log-loss only between runs with the same `smote`.

!!! warning "SMOTE is binary only"

    smotefamily oversamples only the single smallest class, against all others pooled,
    so on more than two classes `smote`, `blsmote` and `adasyn` become `balance`, which
    `""` picks there anyway. `balance` copies rows, so a wide gap means copying the
    smallest class many times. Where the majority dominates (cFMD case study: 2,467 dairy
    samples against 75 of fermented grains; [class distribution](../cfmd/index.md)),
    `none` with the default decision rule, scored on balanced accuracy, which weights
    every class equally, is the better answer.

!!! warning "`blsmote` stops the run"

    Borderline-SMOTE (smotefamily) uses only the minority samples near the class border
    and stops with `K cannot exceed the size of DANGER` when a training part has K or
    fewer of them. That depends on the data, the fold and the settings tried, so it cannot
    be ruled out before a run. Step 10 therefore stops a run in which `blsmote` would
    balance, before selection and tuning, and names `smote`, `adasyn` and `balance`
    instead.

## References

1. Aitchison J (1982). The statistical analysis of compositional data. *Journal of the
   Royal Statistical Society Series B* 44(2):139–160.
   <https://doi.org/10.1111/j.2517-6161.1982.tb01195.x>
2. Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of
   microarray gene-expression data. *PNAS* 99(10):6562–6566.
   <https://doi.org/10.1073/pnas.102102699>
3. Balvočiūtė M, Huson DH (2017). SILVA, RDP, Greengenes, NCBI and OTT — how do these
   taxonomies compare? *BMC Genomics* 18(Suppl 2):114.
   <https://doi.org/10.1186/s12864-017-3501-4>
4. Blanco-Míguez A, Beghini F, Cumbo F, et al. (2023). Extending and improving
   metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4.
   *Nature Biotechnology* 41(11):1633–1644. <https://doi.org/10.1038/s41587-023-01688-w>
5. Breiman L (2001). Random forests. *Machine Learning* 45:5–32.
   <https://doi.org/10.1023/A:1010933404324>
6. Chawla NV, Bowyer KW, Hall LO, Kegelmeyer WP (2002). SMOTE: synthetic minority
   over-sampling technique. *Journal of Artificial Intelligence Research* 16:321–357.
   <https://doi.org/10.1613/jair.953>
7. Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ (2017). Microbiome datasets are
   compositional: and this is not optional. *Frontiers in Microbiology* 8:2224.
   <https://doi.org/10.3389/fmicb.2017.02224>
8. Guyon I, Weston J, Barnhill S, Vapnik V (2002). Gene selection for cancer
   classification using support vector machines. *Machine Learning* 46(1–3):389–422.
   <https://doi.org/10.1023/A:1012487302797>
9. Han H, Wang WY, Mao BH (2005). Borderline-SMOTE: a new over-sampling method in
   imbalanced data sets learning. In *Advances in Intelligent Computing*, Lecture Notes
   in Computer Science, 878–887. <https://doi.org/10.1007/11538059_91>
10. Hastie T, Tibshirani R, Friedman J (2009). *The Elements of Statistical Learning*.
    Springer Series in Statistics. <https://doi.org/10.1007/978-0-387-84858-7>
11. He H, Bai Y, Garcia EA, Li S (2008). ADASYN: adaptive synthetic sampling approach
    for imbalanced learning. *2008 IEEE International Joint Conference on Neural
    Networks*, 1322–1328. <https://doi.org/10.1109/IJCNN.2008.4633969>
12. Johnson JS, Spakowicz DJ, Hong BY, et al. (2019). Evaluation of 16S rRNA gene
    sequencing for species and strain-level microbiome analysis. *Nature
    Communications* 10:5029. <https://doi.org/10.1038/s41467-019-13036-1>
13. Knights D, Costello EK, Knight R (2011). Supervised classification of human
    microbiota. *FEMS Microbiology Reviews* 35(2):343–359.
    <https://doi.org/10.1111/j.1574-6976.2010.00251.x>
14. Martín-Fernández JA, Hron K, Templ M, Filzmoser P, Palarea-Albaladejo J (2015).
    Bayesian-multiplicative treatment of count zeros in compositional data sets.
    *Statistical Modelling* 15(2):134–158. <https://doi.org/10.1177/1471082X14535524>
15. McMurdie PJ, Holmes S (2014). Waste not, want not: why rarefying microbiome data is
    inadmissible. *PLOS Computational Biology* 10(4):e1003531.
    <https://doi.org/10.1371/journal.pcbi.1003531>
16. Palarea-Albaladejo J, Martín-Fernández JA (2015). zCompositions — R package for
    multivariate imputation of left-censored data under a compositional approach.
    *Chemometrics and Intelligent Laboratory Systems* 143:85–96.
    <https://doi.org/10.1016/j.chemolab.2015.02.019>
17. Strobl C, Boulesteix AL, Zeileis A, Hothorn T (2007). Bias in random forest
    variable importance measures: illustrations, sources and a solution. *BMC
    Bioinformatics* 8:25. <https://doi.org/10.1186/1471-2105-8-25>
18. van der Maaten L, Hinton G (2008). Visualizing data using t-SNE. *Journal of
    Machine Learning Research* 9:2579–2605.
    <https://jmlr.org/papers/v9/vandermaaten08a.html>
19. Weiss S, Xu ZZ, Peddada S, et al. (2017). Normalization and microbial differential
    abundance strategies depend upon data characteristics. *Microbiome* 5:27.
    <https://doi.org/10.1186/s40168-017-0237-y>
