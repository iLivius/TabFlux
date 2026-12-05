# Provenance: MetaFlux demo tables, PRJNA562911 (16S V4)

These tables come from one MetaFlux amplicon run on the 144 16S libraries of BioProject
PRJNA562911. They are the input of TabFlux's amplicon demo.

## Data

- **Study.** Hossain Z, Hubbard M, Gan Y, Bainard LD (2021). Root rot alters the
  root-associated microbiome of field pea in commercial crop production systems. *Plant and
  Soil* 460:593-607. doi:10.1007/s11104-020-04779-8.
  - BioProject PRJNA562911, SRA study SRP219850, submitted by Agriculture and Agri-Food
    Canada, Swift Current.
  - The BioProject carries no publication link. The paper is matched to it by authors,
    institute and design.
- **Libraries used.** The 144 16S libraries, whose library names start with `bact_`.
  - Illumina MiSeq, 2 × 250 bp.
  - Primers 515F `GTGCCAGCMGCCGCGGTAA` and 806R `GGACTACHVGGGTWTCTAAT` (V4), with phased
    spacers of 0-3 bases before each primer.
  - The fungal ITS and oomycete libraries of the same BioProject were not used.
- **Design.** Read from each BioSample's `source_material_id`, for example "root_bacteria -
  Healthy pea - location 1 - plant 1":
  - 2 health classes (healthy and diseased plants) × 9 commercial fields × 2 compartments
    (roots and rhizosphere) × 4 plants;
  - every field holds both health classes;
  - for all 144 runs, the BioSample attributes agree with the library names (for example
    `bact_Pea-Hel-Loc1-Pl1`).
- **Download.**
  - Source: ENA, through the Portal API file report and HTTPS from `ftp.sra.ebi.ac.uk`,
    on 17 November 2026.
  - 288 FASTQ files, 3.8 GB. Every file passed its MD5 check against the value ENA
    publishes.
  - Files were named `{run}_R1.fastq.gz` and `{run}_R2.fastq.gz`. The sample names are the
    SRA run accessions.
- **Reads.** 14,230,527 read pairs in total. Per run: 69,645 to 126,372 (median 98,287).
  These counts equal ENA's `read_count` for every run.
- **Reuse.** These are public INSDC data. They carry no explicit licence, and INSDC places
  no restriction on their use. Please cite the BioProject and the paper.

## Software

- **MetaFlux v2.7.0** (https://github.com/iLivius/MetaFlux, tag `v2.7.0`).
  - Cite this version as doi:10.5281/zenodo.24714663.
  - The run printed "MetaFlux v2.7.0" at start-up.
- **Snakemake** 9.23.1, with the conda environments pinned by v2.7.0:
  - cutadapt 4.9 and Falco 1.2.4;
  - bowtie2 2.5.5 (PhiX removal);
  - DADA2 1.34.0 on R 4.4.3;
  - Metaxa2 2.2.3;
  - VSEARCH 2.32.0 (SINTAX);
  - MultiQC 1.35.
- **Settings.** `config_used.yaml` lists every setting that differs from the template
  `config/config.yaml` of v2.7.0; all other settings are the template defaults.
  Machine paths are replaced by placeholders.
  - Template defaults that matter here: SINTAX with a cutoff of 0.8, Metaxa2 extraction and
    its organelle filter on, automatic truncation (quality method), automatic ASV length
    window, DADA2 `pool: false`, error model `auto`, seed 42, no tree.
  - Taxon filter: keep `d__Bacteria` and `d__Archaea`; discard `o__Chloroplast` and
    `f__Mitochondria`, together with the best-hit check of the discard tokens at 50 %
    support.

## Reference databases

- **SILVA 144**, as published by the SILVA team in DADA2 format.
  - File: `silva_nr99_v144_toGenus_trainset.fa.gz`, from
    https://www.arb-silva.de/fileadmin/silva_databases/release_144/DADA2/1.36.0/SSU/silva_nr99_v144_toGenus_trainset.fa.gz.
  - MD5 `9e8a4c92c81efeeecdd091b1249f40fd`, the value SILVA publishes. SHA-256
    `36b76db468e30887ced63e9d00c9f7a94e774795578c2d122572e1575aee85d7`.
  - MetaFlux built two files from it during this run:
    - the 7-rank training set, keeping SILVA's names (`silva_other: verbatim`);
    - the SINTAX file used for classification, with 659,032 records. SHA-256 of the
      uncompressed file:
      `5395bb623ef28f9cb31c830934ee78a8d891c1101d614a2c964289301cee332b`.
  - Ranks: Domain, Kingdom, Phylum, Class, Order, Family and Genus (`d__ k__ p__ c__ o__ f__
    g__`). SILVA's SINTAX file stops at genus, so no ASV has a species.
- **PhiX**: NCBI assembly GCF_000819615.1, MD5 `2cab28bfc66c537c5bc39dabb27fe32f`.
  - Its bowtie2 index was built by an earlier MetaFlux run on the same reference folder;
    this run reused it.

## The run

- **Run.** 1 December 2026, 70 minutes on 24 cores. 1,893 jobs, finished without an
  error.
- **Length probe.** MetaFlux cut the 515F/806R amplicon out of SILVA 144 in silico (PCR mode,
  error rate 0.2).
  - 607,008 products: median 253 bp, q1 253, q3 253, p95 255.
  - Left out of these statistics: 23,934 chloroplast, mitochondrial and eukaryote
    references, and 883 products holding a second forward-primer site.
- **Truncation.** R1 at 228 and R2 at 214, with an overlap margin of 175 bp.
  - R1: 228 bp is the length that 95 % of the reads still reach after the primer and spacer
    are removed. Quality never limited R1.
  - R2: the lower quartile of quality falls below Q20 from position 215.
- **Error models.** The loess fit, chosen automatically because the filtered reads carry
  continuous quality values: 26 distinct values in R1 and 27 in R2, Q12-Q40.
  - Both models converged: R1 in 6 rounds (code `R1:f39b1341`), R2 in 7 (code `R2:a28dcd4b`).
- **ASV length window.** 203-305 bp, that is probe q1 − 50 and p95 + 50.

| Step (`read_tracking.txt` column) | Read pairs, all samples | % of raw |
|---|--:|--:|
| raw | 14,230,527 | 100.0 |
| nophix (PhiX removed) | 14,062,450 | 98.8 |
| stripped (both primers found and removed) | 13,899,230 | 97.7 |
| filtered (maxEE 2 and 5, truncation) | 10,198,593 | 71.7 |
| denoised | 9,924,894 | 69.7 |
| merged | 9,214,758 | 64.8 |
| non_chimeric | 9,117,171 | 64.1 |
| post_extraction (Metaxa2) | 9,116,811 | 64.1 |
| post_length_filter | 9,116,811 | 64.1 |
| post_taxonomy_filter (final) | 8,073,951 | 56.7 |

- **Merging.** Per sample, a median of 93.6 % of the denoised pairs merged (lowest 81.6 %).
  Chimeras took a median of 0.4 % of the merged reads.
- **ASVs.**
  - 27,035 after chimera removal.
  - Metaxa2 recognised 26,993 as SSU rRNA. The 42 it did not recognise held 360 reads.
  - No two of the 26,993 extracted sequences were identical, so no ASVs were merged.
  - All 26,993 fell inside the length window.
  - The taxon filter removed 158 ASVs, leaving **26,835 in the final table**:
    - 137 by the discard tokens;
    - 8 more by the best-hit check;
    - 13 more only because Metaxa2 called them chloroplast or mitochondria.
- **Samples dropped:** none. Final read pairs per sample: 34,458 to 75,450 (median 55,915).
- **Organelle reads are a root matter.**
  - Root samples: the taxon filter removed a median 20.5 % of the reads (range 0-49 %).
  - Rhizosphere samples: a median 0.2 % (range 0-2.6 %).

## Points worth knowing

- **Five ASVs carry a shortened sequence.** Metaxa2 cut 31 bases off the 3′ end of five ASVs,
  from 253 to 222 bp. All five are Sphingobacteriaceae (*Mucilaginibacter*,
  *Sphingobacterium*), with 457 reads together.
  - Their row name in `asv_table_seqs.txt` is the 222 bp sequence.
  - No two ASVs became identical, and all 26,835 row names are distinct.
- **Healthy roots dominated by one ASV.** In 19 of the 36 healthy root samples, one
  Rhizobiaceae ASV holds more than half of the reads, and more than 90 % in 7 of them.
  - No diseased root sample and no rhizosphere sample shows this.
  - The five samples with the fewest ASVs (21-54) are among the 19.
  - This is likely the nodule symbiont of pea, a real feature of the data, and a strong
    signal for a classifier of plant health.
- **Richness by compartment.** ASVs per sample: median 355 in roots (range 21-711), median
  1,304 in the rhizosphere (685-1,736).
- **Harmless messages in the logs.**
  - Cutadapt: "The adapter is preceded by 'A' extremely often ... Ignore this warning when
    trimming primers", in every sample.
  - bowtie2: "Failed to launch x86-64-v3 version, staying with default", a CPU-feature
    choice that does not change the result.
  - MetaFlux: a note that the read-length cap set the R1 and R2 ceilings. This is expected
    with phased spacers.
  - R's plotting steps: "Fontconfig warning: using without calling FcInit()", twice in the
    console. The plots are written normally.

## Files

| File | Content |
|---|---|
| `asv_table_seqs.txt.gz` | `06.taxonomy/asv_table_seqs.txt` exactly as MetaFlux wrote it, gzipped with `gzip -n -9`. One row per ASV, named by its sequence; one column per sample (read counts); `taxonomy` last. The first header cell, `sequence`, names the row column. 26,835 ASVs × 144 samples. SHA-256 of the uncompressed file in `SHA256SUMS`. |
| `read_tracking.txt` | `stats/read_tracking.txt`: read pairs per sample after each step (table above). |
| `metadata.tsv` | One row per sample: `sample` (SRA run), `biosample`, `health` (Healthy / Diseased), `field` (1-9), `compartment` (root / rhizosphere), `plant` (1-4), `lat_lon`, `collection_date` (BioSample attributes), `read_pairs_raw` (read pairs in the downloaded files). |
| `config_used.yaml` | The run config, with placeholders for machine paths. |
| `SHA256SUMS` | SHA-256 of the files made with these tables, and of `asv_table_seqs.txt` before gzip. |
