# What TabFlux downloads

Nothing here is fetched by hand. TabFlux downloads each item itself, at the moment given below, and keeps it for later runs. Sizes are in MB (1 MB = 1,000,000 bytes).

| | TabPFN 3.5 weights | TabPFN 2.5 weights | cFMD profiles |
|---|---|---|---|
| What it is | the trained model of TabPFN, the default version | an older version of the model | the species tables and the sample information of public food metagenomes |
| Needed when | `tabpfn` is in `methods.pick` (a config without that key picks `tabpfn` alone) | the same, with `runtime.tabpfn.model_version: "v2.5"` and the older environment `tabflux-tabpfn-gpu` | `input.source: cfmd` |
| Source | Hugging Face, `Prior-Labs/tabpfn_3_5`: `tabpfn-v3.5-20260909.safetensors` | Hugging Face, `Prior-Labs/tabpfn_2_5` | GitHub, `SegataLab/cFMD`, release `v1.3.2` |
| Size | 876 MB | 43 MB | 5.3 MB for the 18 datasets of the cFMD demo, 14.3 MB for all 107 |
| Downloaded | in step 13 of a run, at TabPFN's first fit | the same | in step 03, which the check of the config runs too |
| Kept in | `~/.cache/tabpfn`; other folders: `TABPFN_MODEL_CACHE_DIR`, or `tabpfn` in the folder that `XDG_CACHE_HOME` names | the same | `input.cfmd.cache_dir`, one folder per release (`<cache_dir>/v1.3.2/`) |
| Needs | the licence accepted in a Prior Labs account, and its key as `TABPFN_TOKEN` | a Hugging Face token as `HF_TOKEN`. Without it, step 02 stops | network access. `GITHUB_TOKEN` is optional |
| Licence | non-commercial use only, and this includes the predictions and explanations that TabPFN gives in a run (`docs/about/licensing.md`) | the same terms | CC BY 4.0: credit cFMD when sharing the data or tables made from them |

## TabPFN: licence and key

- Each user accepts the licence in their own account, at <https://platform.priorlabs.ai> under **Licenses**, and creates a key under **API Keys**. The site shows a key only once. It expires after 30 days unless the user chooses otherwise.
- The key goes into `~/.Renviron` as `TABPFN_TOKEN=<key>`. A second line, `TABPFN_NO_BROWSER=1`, keeps TabPFN from trying to open a browser when a key is refused, which a run in the background cannot do. R keeps a comment after a value as part of the value, so no comment goes there.
- A missing key, a refused or expired one and a licence that is not accepted give the same error, `TabPFNLicenseError`. With an expired key, the user creates a new one.
- Weights that are already in the folder need no key and no network.
- Without the licence, TabFlux runs with its other learners.

## cFMD: folder and limits

- The folder is best shared by all cFMD runs of this machine and lies outside every output folder. A later run checks the files that are there and downloads only what is new or damaged.
- The demo configs name `/work/out/cfmd_cache`, which exists only in the container. Without the key, TabFlux uses `input/cfmd_cache` in the repository, which git ignores.
- Listing the release takes one GitHub request per taxonomic level. Without a token, GitHub allows 60 requests an hour per public address, shared by all machines of an institute's network. A `GITHUB_TOKEN` in `~/.Renviron` raises the limit.
- When GitHub cannot be reached, a run uses the files it has and says so in the report. With none, it stops.

## Free space

`check-setup` tests the disk of the output folder and of TMPDIR, not the disks of these two folders. Before a download, look with `df -h <folder>`.

Sources: `docs/getting-started/installation.md` (Tables 4 to 6), `docs/reference/configuration.md`, `docs/cfmd/database.md`, `docs/cfmd/running.md` (Practicalities), `conda/README.md`.
