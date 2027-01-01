# The checks of tools/preflight.py

The names are those of the report. A FAIL stops a launch: `tools/launch.py` runs the same checks and refuses. A WARN needs the user's decision, and then `--accept-warnings`. A check that does not apply to the config is not in the report: without `tabpfn` in `methods.pick` there is no line on TabPFN.

The checks only read, and no key or token is ever printed.

## The machine

| Check | What it tests | WARN | FAIL | What to do |
|---|---|---|---|---|
| `Rscript` | R, which runs every step | not R 4.5, or not the R of the active conda environment: its packages may be missing or of other versions | not found | `conda activate tabflux-r`, then start Claude Code again |
| `quarto` | Quarto, which builds the report. TabFlux stops at once without it | - | not found | the same |
| `screen` | `launch.py` starts the run in a detached screen session, which goes on after you log out | - | not found | the user installs `screen`, or asks the administrator for it |
| `memory` | the machine's memory, used or not | less than 16 GB in total: on 16 threads the cFMD demo held up to 11.3 GB (`docs/cfmd/running.md`), and the amplicon demo with the random forest alone up to 11.7 GB, in step 19 | less than 2 GB | lower `execution.num_jobs` and `execution.num_threads` (each worker holds a copy of the data), or use a larger machine |
| `output folder` | `output.dir`: the free space on its disk, and where the folder lies | little free space | too little space; the user may not write there; it is empty; it is the repository, contains it, or is `runs/` | a new folder of its own for this run, outside the repository or in a folder that git ignores |
| `TMPDIR` | the folder for temporary files: it exists and has free space. The preflight on its own looks at the shell's `TMPDIR`, else `/tmp`; `launch.py` looks at the `tmpdir` recorded in `machine.json`, which the run then gets | little free space | it does not exist, is not a folder, or has too little space | free space, or another folder (`check-setup`, step 7). The dry run of `launch.py` then checks the recorded folder |
| `repository root` | the checks run in the top folder of TabFlux | they do not: then the guard and the deny rules are not active either | - | start Claude Code again in the top folder |
| `protected roots` | the folders that the guard keeps read-only (`machine.json`) | none is listed, an entry does not exist or cannot be used, or an entry contains the repository | - | `check-setup`, steps 5 and 6 |
| `input folder <keys>` | the folders of the input tables are among the protected ones | they are not, or the path does not exist | - | `check-setup`, step 5 |
| `machine facts` | `machine.json` can be read | - | it cannot | the user repairs the file, as the report says |

## The config

| Check | What it tests | FAIL | What to do |
|---|---|---|---|
| `run config` | the file is valid YAML | it cannot be read | correct the line that the message names |
| `input files` | the training tables (only with `input.source: files`, the default): `input.counts_path` with `input.taxa_path`, or `input.asv_path` for one combined table, and `input.meta_path` | a file does not exist or may not be read, no table is set, or both layouts are set | correct the path (a relative path starts at the repository), or the user gets the right to read the file. With two layouts, set the keys of the unused one to `""` |
| `external test set` | the tables of a second study, used only for testing (only when `input.test_counts_path` is set). A rank such as genus also needs its taxonomy, `input.test_taxa_path` | a file does not exist, may not be read or is not set | the same. Step 18 is the first to read these files, after all the training, so a mistake would cost the whole run |
| `output.run_date` | a date written as YYYY-MM-DD. It is the first part of the run folder's name | empty, or not a date | today's date for a new run; for a resume the date at the start of the existing `*_saved_learners` folder. Empty means today, so a run resumed on a later day would start from zero in a new folder |
| `container path` | `output.dir`, and with cFMD input also `input.cfmd.cache_dir` | the path starts with `/work`, which exists only in the container. The demo configs have such paths | a folder on this machine |
| `runtime.tabpfn.hf_token` | no token stands in the config: every run record keeps a copy of the config | the key is filled | the user moves the token to `~/.Renviron` as `HF_TOKEN=<token>` and sets the key to `""` |

## TabPFN and cFMD

The lines on TabPFN appear only with `tabpfn` in `methods.pick`. A config without that key picks `tabpfn` alone.

| Check | What it tests | WARN | FAIL | What to do |
|---|---|---|---|---|
| `TabPFN's Python` or `conda environment` | the Python that runs TabPFN. The first of these that is given decides: `runtime.tabpfn.python`, the variable `TABPFN_PYTHON`, `runtime.tabpfn.env_name` | conda cannot be asked, knows the environment only by its folder, or has it in a folder where TabFlux may not find it by its name | it does not exist | FAIL: the user makes the environment (`conda env create -f conda/tabflux-tabpfn35-gpu.yml`), or corrects what the message names. WARN: the environment's full folder in `runtime.tabpfn.env_name` |
| `GPU` | `nvidia-smi` finds an NVIDIA GPU | it does not: TabPFN then takes several times as long | - | another machine, a config without `tabpfn`, or a longer run |
| `TabPFN weights` | version v3.5: the weights file is in the cache folder, or a key is set to download it. Other 3.x versions: a key is set. Versions before 3: `HF_TOKEN` is set | v3.5: the weights are missing and a key is set, so step 13 downloads them. Other 3.x versions: no key is set, and whether the weights are there is not known | v3.5: the weights are missing and no key is set. Versions before 3: `HF_TOKEN` is missing | `get-databases` |
| `TABPFN_NO_BROWSER` | only when weights must be downloaded: TabPFN does not try to open a browser when the key is refused, which a run in the background cannot do | it is not set to 1 | - | the user puts `TABPFN_NO_BROWSER=1` into `~/.Renviron` |
| `cFMD profiles` | `input.cfmd.cache_dir` holds the profiles of all datasets that the config names, and the user may write to it, because TabFlux writes into it in every run (only with `input.source: cfmd`) | some profiles are missing: the check of the config, or the run, downloads them | the folder cannot be written to, or `cache_dir` is empty | WARN: ask before either one runs (`get-databases`). FAIL: another folder |
| `databases` | shown as PASS when the config needs no download | - | - | nothing |

A key counts as set when one of these holds it, and the last one that names it wins: the shell, `analysis/.Renviron`, `~/.Renviron`, the repository's `.Renviron`. TabPFN also finds a key that it saved itself in `~/.cache/tabpfn/auth_token` or `~/.tabpfn/token`. Whether a key is still valid is known only when TabPFN uses it: a Prior Labs key expires after 30 days unless the user chose otherwise.

## What these checks do not test

The other settings of the config, whether the tables fit together, and the R packages. `Rscript scripts/run_multi_tax_levels.R --check <config>` tests them: it runs steps 01 to 10 of every level on the real input, in a temporary folder (`configure` skill, step 8). Nothing tests what the tables of an external test set hold before step 18 reads them: tell the user so when `input.test_counts_path` is set.
