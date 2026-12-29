# Your own data

**What this page covers.** The input files, what TabFlux checks, drops or cannot check before
fitting, the settings a new dataset needs, and the optional external test set, for amplicon
tables (ASVs, amplicon sequence variants: one exact sequence each) with their taxonomy and for
MetaPhlAn profiles (SGBs, species-level genome bins).

**The problem.** Tables from different pipelines differ in orientation, identifiers and
taxonomy format; most mismatches change the data without stopping a program. An ID such as
`ASV_12` is numbered per dataset, so it names different organisms in two tables; only the
sequence identifies an ASV across studies
([Callahan et al. 2017](https://doi.org/10.1038/ismej.2017.119)). Databases put different
numbers of ranks above the genus, so a taxonomy string read by position can put a family in
the genus column (Figure 1). Reads not named at the chosen rank are dropped, and the other
taxa's shares become shares of what is left
([Gloor et al. 2017](https://doi.org/10.3389/fmicb.2017.02224)).

**How TabFlux handles it.** It reads three tables joined on their first columns
([The three files](#the-three-files)), names each ASV by a hash of its sequence and reads
taxonomy strings by their rank prefixes ([How features are named](#how-features-are-named)).
A problem it can detect in the training files stops the run before fitting; what it drops is
counted in the report ([What TabFlux checks before fitting](#what-tabflux-checks-before-fitting)).
An external test set is prepared like the training data
([The external test set](#the-external-test-set)).

## The three files

**Table 1.** The input files: comma- or tab-separated text, gzipped or not. The first column
holds the IDs, whatever its header, read as text (`001` is not `1`). Relative paths are read
from the TabFlux folder (`/work` in the container).

| file (config key) | required | one row per | first column | other columns | cell values |
|---|---|---|---|---|---|
| `input.counts_path` | yes, unless `input.asv_path` or `input.source: cfmd` | feature | feature IDs | one per sample, headed by the sample ID | read counts or relative abundances, as proportions or percent (each sample is divided by its total); not rarefied ([McMurdie and Holmes 2014](https://doi.org/10.1371/journal.pcbi.1003531)); not log- or CLR-transformed (centred log-ratio) |
| `input.taxa_path` | with `counts_path` | feature | the same IDs, any order; extra rows ignored | optional `sequence`; rank columns `Kingdom` … `Species` (any case) and/or a `;`-separated `taxonomy` string | names ([Table 3](#how-features-are-named)) |
| `input.meta_path` | yes, unless `input.source: cfmd` | sample | sample IDs as in the count-table headers (case-sensitive) | the target column, the grouping column, others ignored | class labels, text or numbers (`0`/`1` used as labels) |
| `input.test_counts_path`, `test_taxa_path`, `test_meta_path`, `test_group` | no | - | - | the same layout, for an external test set | [The external test set](#the-external-test-set) |

Rows of the amplicon demo ([Hossain et al. 2021](https://doi.org/10.1007/s11104-020-04779-8))
and the cFMD demo:

```text
# counts.csv (amplicon demo; sequences shortened here to 20 nt, a real file holds all 253)
feature_id,SRR10043680,SRR10043710,SRR10043721
TACGAAGGGGGCTAGCGTTG...,130,62,30139
TACGGAGGATCCAAGCGTTA...,1247,4287,1924
TACGGAGGGTGCAAGCGTTA...,60,861,215

# taxa.csv (the taxonomy strings as MetaFlux wrote them from SILVA 144)
feature_id,taxonomy
TACGAAGGGGGCTAGCGTTG...,d__Bacteria;k__Pseudomonadati;p__Pseudomonadota;c__Alphaproteobacteria;o__Hyphomicrobiales--other;f__Rhizobiaceae
TACGGAGGATCCAAGCGTTA...,d__Bacteria;k__Pseudomonadati;p__Bacteroidota;c__Flavobacteriia;o__Flavobacteriales;f__Flavobacteriaceae;g__Flavobacterium
TACGGAGGGTGCAAGCGTTA...,d__Bacteria;k__Pseudomonadati;p__Bacteroidota;c__Chitinophagia;o__Chitinophagales;f__Chitinophagaceae;g__Niastella

# meta.csv (other columns of the demo's metadata.tsv left out)
sample,health,field
SRR10043680,Diseased,4
SRR10043710,Diseased,4
SRR10043721,Healthy,5

# a taxa.csv row with rank columns and the string (cFMD v1.3.2, as TabFlux writes it)
feature_id,Kingdom,Phylum,Class,Order,Family,Genus,Species,taxonomy
Lactococcus_lactis__SGB7985,Bacteria,Firmicutes,Bacilli,Lactobacillales,Streptococcaceae,Lactococcus,lactis,Bacteria;Firmicutes;Bacilli;Lactobacillales;Streptococcaceae;Lactococcus;lactis
```

### From common pipelines

**Table 2.** How five common sources map onto the three files.

| source | give TabFlux | `dataset.tax_level` | watch out |
|---|---|---|---|
| DADA2 ([Callahan et al. 2016](https://doi.org/10.1038/nmeth.3869)) | counts = the sequence table transposed (sequences as rows); taxa = the `assignTaxonomy` (and `addSpecies`) table, sequences as IDs | `asv` or a rank | untransposed, as `input.asv_path`, it is used as it is ([Legacy single-file layout](#legacy-single-file-layout)) |
| MetaFlux v2.7.0 | `input.asv_path` = `06.taxonomy/asv_table_seqs.txt` as written, plus `meta_path` | `asv` or a rank (the demo: genus) | with SILVA 144 and SINTAX the names stop at the genus |
| QIIME 2 | counts = the feature table as text, one row per feature; taxa = `taxonomy.tsv` with `Taxon` renamed to `taxonomy` | `asv` or a rank | without the rename, a run at a rank stops at the start |
| MetaPhlAn 4 ([Blanco-Míguez et al. 2023](https://doi.org/10.1038/s41587-023-01688-w)) | counts = the SGB rows, in percent; taxa = their lineage | `SGB` or a rank | [MetaPhlAn profiles](#metaphlan-profiles) |
| cFMD ([Carlino et al. 2024](https://doi.org/10.1016/j.cell.2024.07.039)) | `input.source: cfmd` writes the three files | `SGB` | [cFMD case study](../cfmd/index.md) |

## How features are named

**Table 3.** How step 05 (Import Data) names features, with examples from the public data.

| input | example | what TabFlux makes of it |
|---|---|---|
| ASV sequences: a `sequence` column, or IDs that are all at least 50 letters of A, C, G, T, U or N | `TACGAAGGGGGCTAGCGTTG…` (253 nt, the amplicon demo's first ASV) | `ASV_2743823e7602`: `ASV_` and the first 12 characters of the MD5 hash of the upper-case sequence, the same in any dataset |
| ASV IDs without sequences | `ASV_12` | kept, with a warning that they mean something only inside this dataset |
| rank columns | `Genus` = `Lactococcus` (cFMD) | each read as the rank it is named after, any case; a rank column wins over the string for its rank |
| `Species` holding the epithet | `Genus` = `Lactococcus`, `Species` = `lactis` (cFMD) | `Lactococcus lactis`: paired with the genus, so unrelated genera that share an epithet are never merged |
| `Species` holding the whole name (genus, then a space or underscore) | `Lactococcus_lactis` (MetaPhlAn) | kept as written, as MetaFlux, UNITE, GTDB and Kraken2 write names |
| taxonomy string with rank prefixes (a field starting with 1–3 lower-case letters and `__`) | `d__Bacteria;k__Pseudomonadati;…;f__Rhizobiaceae` (the demo's first ASV) | each rank from its own prefix, wherever it sits; kingdom falls back to `d__` without `k__`; no field for a rank = unassigned (Figure 1) |
| taxonomy string without prefixes | `Bacteria;Firmicutes;…;Lactococcus;lactis` (cFMD) | read by position: field 1 = kingdom … field 7 = species; an empty field = unassigned |
| SILVA 132 string with level numbers | `D_0__Bacteria;D_1__Firmicutes;…;D_5__Bacillus` | read by position; `D_0__` … `D_6__` removed from the names |
| placeholders | `g__uncultured` | unassigned: empty, a bare prefix, NA, nan, null, none, unknown, unclassified, unassigned, uncultured, unidentified, metagenome, uncultured bacterium, uncultured organism, uncultured soil bacterium, Ambiguous_taxa (any case); any other label is a name |

<figure markdown="span">
  ![Diagram: one SILVA 144 taxonomy string read rank by rank by position, where the family Rhizobiaceae lands in the genus row, and by prefix, where the genus stays unassigned.](../assets/diagrams/taxonomy-prefix-vs-position.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. The taxonomy string of the amplicon demo's most abundant ASV
  (<code>ASV_2743823e7602</code>, SILVA 144), one row per rank, read by position (middle;
  field 6 = genus) and by prefix (right, as TabFlux does). SILVA 144 puts a kingdom
  (<code>k__</code>) after the domain, so by position each rank from phylum down takes the
  field above and the genus row gets the family Rhizobiaceae; by prefix, the genus stays
  unassigned. Amplicon demo (PRJNA562911, genus), TabFlux 1.7.0. At genus level this ASV's
  reads (13.8 % of the demo's reads) are dropped; it holds over
  half the reads of 19 of the 36 healthy root samples and of no diseased sample, so the share
  kept differs between classes (Table 5).</figcaption>
</figure>

At ASV level the report labels each ASV with the last two ranks its taxonomy names
(`ASV_2743823e7602 (o__Hyphomicrobiales--other; f__Rhizobiaceae)`): give the taxon table even
then.

## What TabFlux checks before fitting

**Table 4.** The input rules; breaking one stops the run in the step given (step 03 runs in the
first seconds, steps 05–08 before any tuning). Messages and fixes:
[The run stops at the start](../troubleshooting.md#the-run-stops-at-the-start).

| what | rules | step |
|---|---|---:|
| config | one training layout: `counts_path` with `taxa_path`, or `asv_path`, or `input.source: cfmd` (`counts_path` alone counts as none); every input file exists (in the container: inside a folder mounted with `-v`); an external test set has its metadata and, at a rank, its taxon table, and is not at SGB level (`tax_level: SGB`, or cFMD input not summed to a rank); `evaluation.outer: lodo` has a `dataset.group` | 03 |
| count table | each sample once; only numbers besides the ID column (a `sequence` or `taxonomy` column belongs in the taxon table); every feature has a row in the taxon table | 05 |
| taxon table, at a rank | that rank's column or a `taxonomy` string (Table 2: QIIME 2); rank columns hold their own rank's names, not another rank's prefixes (e.g. `f__` values under `Genus`); at species level, `Species` with `Genus`; at least one feature named (a `|`-separated lineage names none) | 05 |
| sequences and levels | each sequence once in the `sequence` column; SGB level only for MetaPhlAn profiles, not for sequences; a samples × features table only at ASV or SGB level | 05 |
| metadata | the target, grouping and protected-attribute columns exist (case-sensitive); a sample listed twice has the same values in them; at least one sample ID shared with the counts; no empty cell in the grouping column | 05 |
| classes | `dataset.positive_class`, when set, names a class, case included (two-class targets; ignored with a note otherwise); two or more classes left after the class filter | 06 |
| values | no negative values (log or CLR values) | 07–08 |

The wrapper checks the four taxon-table rules once more before any level runs, so a list of
levels stops before the first one. To test all rules without training a model, start the
wrapper with `--check` ([Running on your own data](quick-start.md#running-on-your-own-data)).

**Table 5.** What TabFlux removes or changes without stopping, and the report line saying so
(in the step's section). Demo values, where the demos had any: amplicon demo (PRJNA562911,
genus) and cFMD demo (cFMD v1.3.2, SGB), TabFlux 1.7.0.

| what | step | what the report shows |
|---|---:|---|
| samples in only one of counts and metadata | 05 | `Samples in both the count table and the metadata: N (used). Only in the count table: … Only in the metadata: …`, only when a side loses samples |
| a sample listed twice in the metadata, same values | 05 | a note; the first row is used |
| samples with an empty class label | 05 | `Dropping N samples with missing '<target>'.` |
| class labels with spaces at either end | 05 | spaces removed, with a note |
| labels that usually mean missing (`N/A`, `unknown`), or differ only in case | 05 | kept as classes of their own, with a warning; only empty cells and NA count as missing |
| a target column of numbers | 05 | used as labels, with a note; `dataset.positive_class` is then the number in quotes (`"1"`) |
| reads of features not named at the rank | 05 | features assigned and share of reads kept, per sample (lowest, median, highest) and median per class. Amplicon demo: 13,457 of 26,835 ASVs, 60.7 % of reads; per sample 0.5 % / 65.1 % / 92.6 %; median Diseased 71.6 %, Healthy 61.3 % ([which total](../workflow/data-preparation.md#which-total-preprocessingrelative_to)) |
| feature names R cannot use as column names | 05 | `Renamed N feature columns …`; originals in `feature_name_map.csv`. 186 genera (amplicon demo); all 4,494 taxa (cFMD demo) |
| samples with zero reads at the modelled level | 06 | `Dropping N sample(s) with zero reads …`, up to ten IDs |
| classes below `preprocessing.min_samples_per_class` | 06 | `Dropping N class(es) with fewer than M samples …`, each class and size. cFMD demo, threshold 50: 8 of 12 categories, 129 of 1,020 samples |
| taxa with no reads in the samples kept | 06 | `Dropping N taxa with no reads in the M samples kept …`. cFMD demo: 541 of 4,494, leaving 3,953 |

Not checked: one amplicon region per table (ASVs from different primer pairs never match);
one reference database and release per table (taxa are matched by name); whether an
unprefixed taxonomy string has the expected ranks (it is read by position); a merged MetaPhlAn
table listing every rank (higher-rank rows become extra features;
[MetaPhlAn profiles](#metaphlan-profiles)).

## The settings that matter

**Table 6.** The keys a new dataset needs, with their values in the template `config.yaml`.
Every other key: [configuration reference](../reference/configuration.md).

| key | template | set it to | details |
|---|---|---|---|
| `dataset.target` | `"outcome"` | the metadata column with the class labels (case-sensitive) | - |
| `dataset.group` | `"study"` | the column saying where a sample comes from; `""` = random folds | read [Grouping](../workflow/grouping.md) first |
| `evaluation.outer` | `"lodo"` | `"lodo"` with a grouping column (without one it stops the run), else `"cv"` | [Evaluation design](../workflow/evaluation.md) |
| `dataset.tax_level` | phylum to species | one or more levels, one run each; `asv` or `SGB` = no aggregation (`SGB` for MetaPhlAn only); not kingdom | [Aggregation](../workflow/data-preparation.md#aggregation-to-a-taxonomic-level) |
| `dataset.positive_class` | `""` | `""` = the smaller class (alphabetically first on a tie); name it for a balanced two-class target (amplicon demo: `Diseased`); a name that is not a class stops the run | - |
| `dataset.id`, `dataset.version` | `"TabFlux"`, `"v1"` | a new version per experiment: with target, level and date they name the run folder that keeps the tuned models | [What a rerun reuses](../reference/output.md#what-a-rerun-reuses) |
| `input.counts_path`, `taxa_path`, `meta_path` | `"input/counts.csv.gz"`, `"input/taxa.csv.gz"`, `"input/meta.csv"` | relative to the repository root, or absolute | [The three files](#the-three-files) |
| `preprocessing.min_samples_per_class` | `5` | the smallest class size kept (the demos: 10 and 50) | [Class filter](../workflow/data-preparation.md#class-filter-and-subsampling) |
| `methods.pick` | `tabpfn`, `ranger` | the learners; TabPFN needs its weights once and is much slower without a GPU | [TabPFN weights](installation.md#tabpfn-weights); [Learners](../workflow/learners.md) |
| `output.dir` | `""` (the project root) | `"/work/out"` in the container | [Running on your own data](quick-start.md#running-on-your-own-data) |

!!! tip "Do a cheap run first"

    `methods.pick: [ranger]`, one `tax_level`, `preprocessing.samples_to_keep: 0.3`,
    `importance.method: "none"` and its own `dataset.version`, so the full run later gets a
    run folder of its own. `samples_to_keep` applies per class after the class filter,
    rounded down, never below `min_samples_per_class`: with the default 5, a class of 10
    keeps 5 and a class of 72 keeps 21. With 10 training samples or fewer, feature selection
    switches to its slower ensemble mode, which needs 5 or more groups, or without groups a
    class of 5 or more training samples
    ([Filtering and feature selection](../workflow/data-preparation.md#filtering-and-feature-selection)).

## The external test set

An external test set holds samples from another study or site, which the final models
predict after all training and evaluation (step 18, External Test Set), refitting nothing. Their files get the training
data's preparation, in the order of Figure 2: summed to the modelled level, lined up with the
taxa the training data had before feature selection (missing ones become zeros, unseen ones
are dropped and counted), normalised sample by sample with the training settings, cut to the
selected taxa. A sample with no read in the training taxa keeps a quality-control row with
empty predictions; when no sample has one, step 18 stops. Only samples labelled with a training
class are scored, overall and per `input.test_group`; controls, unlabelled samples and other
conditions are predicted only.

- **Files.** The three-file layout; a MetaFlux single table can be both `test_counts_path` and
  `test_taxa_path`. The test metadata's first column holds the sample IDs; the target column
  is optional (without it, no metrics). A `test_group` column not found gives a warning and no
  per-group metrics; a sample with an empty cell there counts only overall. A test sample
  with a training sample's ID gives a warning; only names are compared, nothing is removed.
- **Sequences.** At ASV level, step 18 needs sequences on both sides (a `sequence` column, or
  sequences as IDs, as DADA2 and MetaFlux write them), checked only after all training and
  evaluation; a refusal names the side that lacks them. The datasets must share exact
  sequences: same amplicon region, same trimming.
- **Labels and metrics.** Spaces at either end of a label are removed; otherwise it must match
  a training class exactly, case included, or the sample is prediction-only (the report lists
  such labels and warns when one differs from a class only in case or spaces). Metrics need 2
  or more scoreable samples (per `test_group` group too) and carry a 95 % bootstrap interval
  from 1,000 resamples.

<figure markdown="span">
  ![Flow diagram: six numbered boxes from summing the external samples to the modelled rank to scoring the predictions, a note on why normalising comes before the cut, and a strip naming the output files.](../assets/diagrams/external-test-path.svg){ width="720" loading=lazy }
  <figcaption>Figure 2. How step 18 predicts and scores an external test set, in six blocks run
  in order: blocks 1–4 prepare each sample as in training, against the training taxa; block 5
  applies the final models; block 6 scores only samples labelled with a training class. The note
  says why normalising comes before the cut to the selected taxa; the bottom strip names the
  files in <code>metrics/</code>. TabFlux 1.7.0. Blocks 1–3 give the read counts of Table
  7.</figcaption>
</figure>

**Table 7.** The quality-control columns of `metrics/external_predictions.csv`. Each row (one
per sample and final model; once for a sample without a prediction) also holds one probability
per class (`prob_<class>`) and the predicted class (`response`).

| column | what it holds | how to read it |
|---|---|---|
| `reads_at_rank` | the sample's reads at the modelled level | - |
| `reads_in_reference` | its reads in the training taxa (before feature selection) | 0 = no prediction |
| `pct_reads_in_reference` | 100 × `reads_in_reference` / `reads_at_rank`, one decimal | low = the model sees only part of the community |
| `below_training_min_depth` | `TRUE` when `reads_in_reference` is below the smallest training sample's reads at the level | less evidence than any training sample had |
| `scoreable` | `TRUE` when predicted and labelled with a training class | only these enter the metrics |
| `label`, `group` | the external target and `test_group` values | empty when absent |

## MetaPhlAn profiles

Support for metagenomic profiles is at the demo stage in this release: the
[cFMD case study](../cfmd/index.md) runs them at SGB level with cross-validation; an external
test set at SGB level stops the run in step 03 (in a list of levels, the levels before it
still run). Fuller support is planned. For your own MetaPhlAn 4 profiles
([Blanco-Míguez et al. 2023](https://doi.org/10.1038/s41587-023-01688-w)):

- keep only the SGB rows (lineages ending in `t__SGB…`);
- give the lineage as rank columns or a `;`-separated `taxonomy` string: TabFlux splits the
  `|`-separated lineage only for `input.source: cfmd`, and as `taxonomy` it names no taxon, so
  step 05 stops at a rank;
- use one MetaPhlAn database version: SGB codes are comparable only within one;
- percentages are fine: step 08 divides each sample by its total;
- `dataset.tax_level`: `SGB` (no aggregation) or a rank. Step 05's warning at SGB level that
  the IDs are dataset-local is meant for ASV IDs, not SGB codes from one database;
- cFMD's completeness filter (samples summing to less than 99 % are dropped) applies only to
  `input.source: cfmd`.

## Legacy single-file layout

`input.asv_path` replaces `counts_path` and `taxa_path`; `meta_path` is still needed. Leave
`asv_path` empty when you use the three files. It takes:

- a BIOM-style features × samples table with a trailing `taxonomy` column, such as MetaFlux's
  `06.taxonomy/asv_table_seqs.txt` (the [amplicon demo](quick-start.md#the-amplicon-demo)):
  read like the three files, sequence IDs hashed, the string read by its prefixes;
- a samples × features table without `taxonomy`: used as it is, at ASV or SGB level only (a
  rank stops the run), names not hashed, no taxonomy labels, no ASV-level external test.

## References

1. Blanco-Míguez A, Beghini F, Cumbo F, et al. (2023). Extending and improving metagenomic
   taxonomic profiling with uncharacterized species using MetaPhlAn 4. *Nature
   Biotechnology* 41:1633–1644. <https://doi.org/10.1038/s41587-023-01688-w>
2. Callahan BJ, McMurdie PJ, Rosen MJ, Han AW, Johnson AJA, Holmes SP (2016). DADA2:
   High-resolution sample inference from Illumina amplicon data. *Nature Methods*
   13(7):581–583. <https://doi.org/10.1038/nmeth.3869>
3. Callahan BJ, McMurdie PJ, Holmes SP (2017). Exact sequence variants should replace
   operational taxonomic units in marker-gene data analysis. *The ISME Journal*
   11(12):2639–2643. <https://doi.org/10.1038/ismej.2017.119>
4. Carlino N, Blanco-Míguez A, Punčochář M, et al. (2024). Unexplored microbial diversity
   from 2,500 food metagenomes and links with the human microbiome. *Cell*
   187(20):5775–5795. <https://doi.org/10.1016/j.cell.2024.07.039>
5. Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ (2017). Microbiome datasets are
   compositional: and this is not optional. *Frontiers in Microbiology* 8:2224.
   <https://doi.org/10.3389/fmicb.2017.02224>
6. Hossain Z, Hubbard M, Gan Y, Bainard LD (2021). Root rot alters the root-associated
   microbiome of field pea in commercial crop production systems. *Plant and Soil*
   460:593–607. <https://doi.org/10.1007/s11104-020-04779-8>
7. McMurdie PJ, Holmes S (2014). Waste not, want not: why rarefying microbiome data is
   inadmissible. *PLoS Computational Biology* 10(4):e1003531.
   <https://doi.org/10.1371/journal.pcbi.1003531>
