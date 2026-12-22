# The database

**What this page covers.** The curated Food Metagenomic Data (cFMD), the public food
metagenomes behind the case study
([Carlino et al. 2024](https://doi.org/10.1016/j.cell.2024.07.039)): what a sample
carries, how the food categories spread over studies, how releases differ, and how
TabFlux turns a release into a run's three input files.

**The problem.** A cFMD study usually brings one food category, one laboratory protocol
and one sequencing platform: 96 of the 109 datasets hold a single category, 105 a single
platform. Protocol steps such as DNA extraction change the reported composition
([Costea et al. 2017](https://doi.org/10.1038/nbt.3960)), so a model can score well by
recognising the study instead of the food
([Wirbel et al. 2021](https://doi.org/10.1186/s13059-021-02306-1)). The file format also
changed between releases.

**How TabFlux handles it.** The cFMD module downloads one pinned release, reads all its
format variants, drops samples with an incomplete profile and datasets too small to hold
out, and writes the same three input files as a user's own data
([How TabFlux reads it](#how-tabflux-reads-it)). `dataset` becomes the grouping column, so
no study is split ([Running it](running.md#the-full-run)); categories under 50 samples are
dropped ([How the categories are distributed](#how-the-categories-are-distributed)).

## What cFMD is

Release v1.3.2 lists 109 datasets and 4,125 samples: one tab-separated profile per
dataset plus `cFMD_metadata.tsv`, under a versioned tag of the GitHub repository
SegataLab/cFMD ([SegataLab 2026a](https://github.com/SegataLab/cFMD)). MetaPhlAn 4 maps
the reads to marker genes and reports a relative abundance per species-level genome bin
(SGB): its species unit, a cluster of genomes from isolates and metagenome assemblies,
many without a species name
([Blanco-Míguez et al. 2023](https://doi.org/10.1038/s41587-023-01688-w)).
`KawaiT_2012` and `RippF_2014` have metadata but no profile, so
`input.cfmd.datasets: []` reads 107 datasets; naming either stops the run
([The cFMD module](../troubleshooting.md#the-cfmd-module)).

## What a sample carries

**Table 1.** The main columns of the metadata file TabFlux writes (34 in all: `sample`,
the 32 cFMD columns and `fermented`; `/` in a column name becomes `_`).

| column | content in v1.3.2 | used by TabFlux as |
|---|---|---|
| `sample` (added) | `<dataset>__<sample_id>`, e.g. `PasolliE_2020__SRS6525485` | key joining counts and metadata |
| `dataset` (cFMD `dataset_name`) | the study (109 values) | `dataset.group` |
| `category` | food category (15 values) | `dataset.target` in both cFMD configurations |
| `type`, `subtype` | finer levels, e.g. `dairy` → `cheese` → `raw_milk_cheese` | possible targets |
| `fermented_non-fermented` | curated fermentation flag: `F` 3,293, `NF` 832 | kept as it is |
| `fermented` (added) | the flag as `fermented` / `non_fermented`; of the seven case-study categories only dairy has both (2,280 / 187) | binary target |
| `country` | three-letter code (54 values, e.g. `ITA`) | possible target |
| `sample_accession`, `run_accession`, … | archive accessions | provenance |
| `sequencing_platform`, `DNA_extraction_kit`, `library_layout`, read counts and lengths | how the sample was sequenced; one kit in 99 of the 100 datasets that record it | not in the models; the reason to group by dataset |
| `n_contigs`, `n_MAGs_*` | cFMD's own assembly and binning (MAGs: metagenome-assembled genomes), not the source of the profiles | not used |

A profile row is one taxon, named by its lineage
(`k__Bacteria|...|s__Lactococcus_lactis|t__SGB7985`), in per cent; each sample sums to 100
up to rounding
([what that means for normalisation](../workflow/data-preparation.md#depth-normalisation)).
The 65 datasets kept for the case study carry 7,847 taxa: 7,777 SGBs (7,653 bacterial, 124
archaeal) and 70 eukaryotic taxa with `EUK` ids, such as *Saccharomyces cerevisiae*
(`EUK4932`). Step 06 drops the 562 taxa no case-study sample holds, leaving 7,285 (56
eukaryotic). A case-study sample holds a median of 19 taxa (1 to 629), so 99.5 % of the
table is zeros.

**Table 2.** How TabFlux names a taxon: the finest MetaPhlAn name joined to its SGB or
`EUK` code, readable and unique.

| what MetaPhlAn names | end of the lineage | feature id | taxa (of 7,847) |
|---|---|---|---:|
| genus and species | <code>g__Lactococcus&#124;s__Lactococcus_lactis&#124;t__SGB7985</code> | `Lactococcus_lactis__SGB7985` | 5,799 |
| genus only; the species is a bin code | <code>g__Natronomonas&#124;s__Natronomonas_SGB86044&#124;t__SGB86044</code> | `Natronomonas_SGB86044__SGB86044` | 417 |
| neither: an unnamed genus-level bin (GGB) | <code>g__GGB63712&#124;s__GGB63712_SGB86065&#124;t__SGB86065</code> | `GGB63712_SGB86065__SGB86065` | 1,561 |
| a eukaryote | <code>g__Aspergillus&#124;s__Aspergillus_glaucus&#124;t__EUK41413</code> | `Aspergillus_glaucus__EUK41413` | 70 |

Metrics, SHAP and selected-feature files use model-safe names
(`Lactococcus.lactis.SGB7985`); `feature_name_map.csv` in the run folder maps them back
([Output files](../reference/output.md#the-run-folder)).

## How the categories are distributed

**Table 3.** The food categories of the 65 datasets with at least ten samples (3,886
samples); the first seven, with at least 50 samples (step 06,
[`preprocessing.min_samples_per_class`](../workflow/data-preparation.md#class-filter-and-subsampling)),
are the case study's classes.

| category | samples | datasets | largest dataset |
|---|---:|---:|---:|
| `dairy` | 2,467 | 38 | 262 |
| `fermented_beverages` | 422 | 4 | 375 |
| `fruits_and_vegetables` | 224 | 10 | 50 |
| `meat` | 197 | 7 | 59 |
| `fermented_meat` | 154 | 7 | 50 |
| `fish` | 141 | 4 | 79 |
| `fermented_grains` | 75 | 3 | 40 |
| `fermented_fruits_and_vegetables` | 48 | 3 | 20 |
| `fermented_seeds` | 47 | 3 | 20 |
| `alcohol` | 37 | 3 | 20 |
| `fermented_tubers_and_roots` | 24 | 2 | 20 |
| `fermented_fish` | 20 | 1 | 20 |
| `other` | 14 | 2 | 11 |
| `probiotics` | 14 | 2 | 10 |
| `fermented_legumes` | 2 | 1 | 2 |

Columns: *largest dataset*: the category's samples in the dataset that holds most of them.

<figure markdown="span">
  ![Seven horizontal bars, one per food category, each split into its datasets; dairy into many small segments, fermented_beverages almost one segment.](../assets/diagrams/cfmd-categories-by-dataset.svg){ width="720" loading=lazy }
  <figcaption markdown="span">Figure 1. Each case-study category as one bar (100 % of
  its samples), split into its datasets, largest first; the dark segment is the largest,
  labelled with its sample count; the right-hand columns give samples and datasets. cFMD
  case study (cFMD v1.3.2, SGB), TabFlux 1.7.0. Dairy spreads over 38 datasets;
  375 of 422 fermented_beverages samples come from one, fish and fermented_grains mostly
  from two (136 of 141, 70 of 75).</figcaption>
</figure>

The seven categories hold 3,680 samples in 57 datasets: 46 datasets hold one of them, 6
hold two and 5 hold three. `fermented_beverages`, `fish` and `fermented_grains` live in
three or four datasets each: a category found in three studies can lose all three to one
test fold and is then missing from that fold's training data
([how they score](results.md#per-category)).

## Releases, and why the tag is pinned

**Table 4.** Format changes in the last three releases, all read by TabFlux
([SegataLab 2026b](https://github.com/SegataLab/cFMD/releases)).

| release | what changed in the files | how TabFlux copes |
|---|---|---|
| v1.3.0 | re-profiled with the MetaPhlAn database vJan25 (vMar22 before), so taxon names changed; a stray line above the header | one tag pinned (`input.cfmd.ref`); a first line starting with an empty cell is skipped |
| v1.3.1 | metadata rows in the profiles removed, except in `HeilCS_2018` (six rows, still in v1.3.2); two cheese datasets added | labels only from `cFMD_metadata.tsv`; rows not starting with `k__` dropped, with a report note |
| v1.3.2 | 681 samples from 22 studies added, first column `clade_name` (other 85 profiles: `sample`) | first column read by position |

Never mix releases: SGB names depend on the MetaPhlAn database version.

## How TabFlux reads it

<figure markdown="span">
  ![Flow chart from the cFMD v1.3.2 release (109 datasets) to the case study's table (57 datasets, 3,680 samples, 7,285 taxa) and the demo's (18 datasets, 891 samples, 3,953 taxa).](../assets/diagrams/cfmd-release-to-table.svg){ width="720" loading=lazy }
  <figcaption markdown="span">Figure 2. cFMD v1.3.2 from the release (top) through the
  module's filters (step 03) and the class filter (step 06) to the model input. Boxes:
  what is left; grey notes: what was removed. Main lane: the case study
  (`config_cfmd_category.yaml`); dashed box: the demo (`config_cfmd_demo.yaml`). cFMD
  case study and cFMD demo (cFMD v1.3.2, SGB), TabFlux 1.7.0. The sample checks remove
  nothing; the ten-sample rule removes 42 datasets (181 samples), the class filter 8
  categories (206 samples).</figcaption>
</figure>

**Table 5.** What the cFMD module does, in order, in step 03 (Set Parameters), with the
case study's counts (the demo's: Figure 2).

| # | what happens | setting (default) | case study |
|---:|---|---|---|
| 1 | list the release (one GitHub API call, with each file's hash); pick the profiles in `input.cfmd.datasets` (`[]` = all with a profile) | `input.cfmd.ref` (`v1.3.2`); `GITHUB_TOKEN` (optional environment variable) | 107 profiles |
| 2 | download the metadata and profiles to `<cache_dir>/<ref>/` (their hashes in `manifest.rds`), reusing a cached copy only if its hash matches | `input.cfmd.cache_dir` (`input/cfmd_cache`; `/work/out/cfmd_cache` in both cFMD configurations) | 107 profiles |
| 3 | read each profile: first column by position, only rows starting with `k__` | - | `HeilCS_2018`: 6 metadata rows dropped |
| 4 | merge on the lineage; a taxon absent from a dataset is 0 there | - | 4,067 samples |
| 5 | drop samples summing below the threshold, in per cent (within 0.001 counts as reaching it); a report warning counts them per dataset | `input.cfmd.completeness_threshold` (99) | none |
| 6 | drop samples without a metadata row | - | none |
| 7 | drop datasets below the minimum size | `input.cfmd.min_samples_per_dataset` (10) | 42 datasets, 181 samples |
| 8 | drop taxa absent from every kept sample; write the three files | - | 65 datasets, 3,886 samples, 7,847 taxa |

The report's Set Parameters section prints rows 1, 3, 7 and 8; the sample counts of rows 4
and 7 were counted from the downloaded profiles.

**Table 6.** The files written for each selection of datasets and thresholds, in
`<cache_dir>/<ref>/subsets/<key>/` (`<key>`: a short hash, named in the report).

| file | content |
|---|---|
| `cfmd_v1.3.2_counts.csv.gz` | `feature_id`, then one column per sample (per cent) |
| `cfmd_v1.3.2_taxa.csv.gz` | `feature_id`, `Kingdom` … `Species` (without the genus name, e.g. `lactis`), `taxonomy` (the seven ranks joined by `;`) |
| `cfmd_v1.3.2_meta.csv` | one row per sample, the columns of Table 1 |
| `selection.txt` | the dataset list, the two thresholds, when the folder was written |

Every run checks each cached file against GitHub's hash and downloads a damaged or changed
copy again; an interrupted download resumes where it stopped. When the release cannot be
listed (offline, or GitHub refusing), the run uses only the cached files and the report
says so; with nothing cached, or a named dataset not cached, it stops and names the cause
(cases and messages: [The cFMD module](../troubleshooting.md#the-cfmd-module)). To work
offline, run the configuration once online first
([Practicalities](running.md#practicalities)). `input.cfmd.*` keys:
[Configuration](../reference/configuration.md#input).

## References

1. Blanco-Míguez A, Beghini F, Cumbo F, et al. (2023). Extending and improving
   metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4.
   *Nature Biotechnology* 41(11):1633–1644. <https://doi.org/10.1038/s41587-023-01688-w>
2. Carlino N, Blanco-Míguez A, Punčochář M, et al. (2024). Unexplored microbial diversity
   from 2,500 food metagenomes and links with the human microbiome. *Cell*
   187(20):5775–5795. <https://doi.org/10.1016/j.cell.2024.07.039>
3. Costea PI, Zeller G, Sunagawa S, et al. (2017). Towards standards for human fecal
   sample processing in metagenomic studies. *Nature Biotechnology* 35(11):1069–1076.
   <https://doi.org/10.1038/nbt.3960>
4. SegataLab (2026a). curatedFoodMetagenomicData (cFMD): repository and README.
   <https://github.com/SegataLab/cFMD>, accessed 12 December 2026.
5. SegataLab (2026b). cFMD release notes, v1.3.0 to v1.3.2.
   <https://github.com/SegataLab/cFMD/releases>, accessed 12 December 2026.
6. Wirbel J, Zych K, Essex M, et al. (2021). Microbiome meta-analysis and cross-disease
   comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology* 22:93.
   <https://doi.org/10.1186/s13059-021-02306-1>
