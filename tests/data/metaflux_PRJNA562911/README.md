# MetaFlux demo data: field pea root rot, 16S V4 (PRJNA562911)

Input of TabFlux's amplicon demo (`config_metaflux_demo.yaml` at the repository root).
It shows the BioFlux chain end to end: public reads, processed by
[MetaFlux](https://github.com/iLivius/MetaFlux), classified by TabFlux.

## The study

Hossain Z, Hubbard M, Gan Y, Bainard LD (2021). Root rot alters the root-associated
microbiome of field pea in commercial crop production systems. *Plant and Soil*
460:593-607. doi:10.1007/s11104-020-04779-8. Reads: BioProject
[PRJNA562911](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA562911) (SRA study SRP219850).

Design of the 144 16S libraries used here: 9 commercial fields × 2 health classes
(healthy and diseased plants) × 2 compartments (roots and rhizosphere) × 4 plants.
Every field holds both classes, so each field can be held out once and the model scored
on plants from a field it has never seen. The BioProject's fungal ITS and oomycete
libraries are not included.

## The files

| File | Content |
|---|---|
| `asv_table_seqs.txt.gz` | MetaFlux's `06.taxonomy/asv_table_seqs.txt`, gzipped, unchanged: one row per ASV named by its sequence, one column of read counts per sample, then the taxonomy string (SILVA 144, `d__` … `g__`). 26,835 ASVs × 144 samples. TabFlux reads it through `input.asv_path`. |
| `metadata.tsv` | One row per sample: `sample` (the SRA run accession, as in the count table), `biosample`, `health` (Healthy / Diseased: the demo's target), `field` (1-9: the demo's grouping column), `compartment` (root / rhizosphere), `plant` (1-4), `lat_lon`, `collection_date`, `read_pairs_raw` (read pairs in the downloaded files). `health` to `collection_date` are decoded from the BioSample attributes. |
| `read_tracking.txt` | Read pairs per sample after each MetaFlux step, raw to final. |
| `config_used.yaml` | The MetaFlux run config, machine paths replaced by placeholders. |
| `PROVENANCE.md` | MetaFlux version, tools, reference database and checksums, download, run statistics, points worth knowing. |
| `SHA256SUMS` | Checksums of the files above, plus one line for the uncompressed table (the SHA-256 of MetaFlux's original `06.taxonomy/asv_table_seqs.txt`). Check with `sha256sum --ignore-missing -c SHA256SUMS`, and the last line with `zcat asv_table_seqs.txt.gz \| sha256sum`. |

## Which MetaFlux

MetaFlux v2.7.0 ([doi:10.5281/zenodo.24714663](https://doi.org/10.5281/zenodo.24714663)),
with the settings in `config_used.yaml`. From v2.7.0 the first header cell of the table
names the row column (`sequence`); MetaFlux up to v2.6.1 left it empty. TabFlux reads
the first column by position, so tables from both work.

## Points worth knowing before reading the results

- **No species level.** MetaFlux classified with SINTAX on SILVA 144, which stops at the
  genus.
- **Organelle reads were removed by MetaFlux.** They are a root matter: a median of 21 %
  of the reads in root samples (range 0-49 %), 0.2 % in rhizosphere samples. The counts
  are the reads that remained.
- **The strongest signal in healthy roots is not in the genus table.** In 19 of the 36
  healthy root samples a single Rhizobiaceae ASV holds more than half of the reads
  (likely the pea nodule symbiont; its V4 sequence matches *Rhizobium leguminosarum*
  references); no diseased root sample shows this. Its genus call (Rhizobium--other,
  support 0.70) is below MetaFlux's 0.8 cutoff, so its taxonomy stops at the family and
  the genus-level demo drops its reads. A family- or ASV-level run would include it.
- **Reads without a genus differ by class in roots.** 61 % of all reads carry a genus:
  38 % in healthy roots, 80 % in diseased roots, 62 % in the rhizosphere. TabFlux's
  relative abundances are shares of the reads that carry a genus, so in many healthy
  root samples every genus looks several times more abundant than its share of all
  reads. Read root-level enrichment of "healthy" genera with that in mind; in the
  rhizosphere the two classes are alike in this respect.
- **Root and rhizosphere samples of a plant share a field**, so they always fall on the
  same side of a split. Fields 5 and 6 lie about 4 km apart and were sampled on the same
  day; leaving one field out treats them as independent.

## Reuse and citation

Public INSDC data, without an explicit licence; INSDC places no restriction on their use.
If you use these tables, cite the paper and the BioProject above, and MetaFlux v2.7.0 for
the processing ([doi:10.5281/zenodo.24714663](https://doi.org/10.5281/zenodo.24714663)).
