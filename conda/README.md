# Conda environments and install files

The software recipes of TabFlux. The Docker image, the reproducible way to run
TabFlux, is built with two files from this folder. The conda environments run
TabFlux on a workstation without the container, e.g. to work through the step
files one by one in an editor.

| file | what it is | used by |
|---|---|---|
| `tabflux-r.yml` | R environment `tabflux-r`: R 4.5, Quarto, compilers, system libraries | the wrapper, or the step files by hand (Positron, VS Code, RStudio, terminal) |
| `install_r_packages.R` | installs the R packages TabFlux calls, mlr3extralearners included | the image build; by hand in `tabflux-r` |
| `tabflux-tabpfn35-gpu.yml` | TabPFN 3.5 environment: Python 3.11, PyTorch 2.9.1 and `tabpfn` 9.0.0 from pip | the `tabpfn` learner; every shipped config names it |
| `tabflux-tabpfn-gpu.yml` | TabPFN v2.5 environment: Python 3.10, conda-forge PyTorch 2.9.1, `tabpfn` 6.0.6 | only with `model_version: "v2.5"` |
| `python_constraints.txt` | exact version of every Python package in the image | the image build only |

R and TabPFN have separate environments because the R torch backend (used by
the `mlp` learner) and TabPFN's PyTorch cannot share an R session; step 02
stops a run that picks both learners.

## Setup

```bash
conda env create -f conda/tabflux-r.yml
conda activate tabflux-r
Rscript conda/install_r_packages.R
```

For the `mlp` learner, also install the R `torch` backend. `CUDA=cpu` picks the
CPU build, as in the image: `mlp` runs on CPU only, and this build is a much
smaller download.

```bash
CUDA=cpu INSTALL_R_TORCH=1 Rscript conda/install_r_packages.R
```

A TabPFN environment is needed only for the `tabpfn` learner:

```bash
conda env create -f conda/tabflux-tabpfn35-gpu.yml  # TabPFN 3.5, shipped default
conda env create -f conda/tabflux-tabpfn-gpu.yml    # TabPFN v2.5
```

`conda env create` takes the newest package versions that fit these files, and
step 02 installs any missing R package from CRAN at run time, so workstations
set up months apart can differ. For numbers you report, use the image.

## Which TabPFN environment runs

`runtime.tabpfn` in the config decides. All four shipped configs (the template
`config.yaml`, the two cFMD ones and the amplicon demo
`config_metaflux_demo.yaml`) name `tabflux-tabpfn35-gpu` and `v3.5`: switch
generation by editing the config, not the environment variables.

`TABPFN_CONDA_ROOT`, `TABPFN_ENV_NAME`, `TABPFN_PYTHON` and
`TABPFN_MODEL_VERSION` apply only where the matching `runtime.tabpfn` field is
empty. A field left out of the config takes the built-in default: `env_name`
`tabflux-tabpfn35-gpu`, `model_version` `v3.5`, `conda_root` and `python`
empty. As `python` is empty in every shipped config, a set `TABPFN_PYTHON`
always decides the Python, whatever `env_name` says: set it instead of
`TABPFN_ENV_NAME` to pin the interpreter directly, and change or remove it
when you switch generation in the config.
`TABPFN_TOKEN` and `TABPFN_NO_BROWSER` have no config field.

```bash
TABPFN_CONDA_ROOT=/path/to/miniconda3
TABPFN_ENV_NAME=tabflux-tabpfn35-gpu
TABPFN_MODEL_VERSION=v3.5
TABPFN_TOKEN=...
TABPFN_NO_BROWSER=1
```

- **Where:** `~/.Renviron`, the project's `.Renviron` or the shell
  environment. A project-level `.Renviron` is read at start-up only by an R
  started in the project folder: the wrapper (`scripts/run_multi_tax_levels.R`)
  if you start it there, but not the step runner it starts in `analysis/`.
  Step 02 therefore reads `~/.Renviron` and then the project's `.Renviron`
  itself in TabPFN runs (the project's lines win), before it chooses the
  Python and the model version, so it sees every line of this block in
  either file.
- **No comment after a value:** R keeps it as part of the value.
  `.Renviron.example` has the same block, commented.
- **`TABPFN_TOKEN`:** an API key of a Prior Labs account (platform.priorlabs.ai:
  accept the TabPFN-3.5 licence under Licenses, then create the key under
  API Keys; it is shown only once and expires after 30 days unless you choose
  otherwise). The package uses the key to confirm the acceptance before it
  downloads the 3.5 weights. `TABPFN_NO_BROWSER=1` stops it from
  trying to open a browser for that acceptance, which a run started by the
  wrapper cannot do.
- **TabPFN v2.5:** `tabflux-tabpfn-gpu`, `v2.5`, and `HF_TOKEN=hf_xxx`, a
  Hugging Face access token; TabFlux stops without it for v2.x.

## Notes

- **GPU:** strongly recommended for TabPFN. On CPU it runs, but much slower: a
  run fits it a few times per outer fold and, when SHAP explains it, makes one
  prediction call per explained sample.
- **`LD_LIBRARY_PATH`:** a list of extra folders where Linux looks for shared
  libraries. The conda-forge PyTorch of `tabflux-tabpfn-gpu` links against MKL
  (Intel's maths library) inside the environment, which Python embedded in R
  finds only through this variable. The wrapper sets it; a run by hand needs
  the export given in `docs/troubleshooting.md`. The pip PyTorch of
  `tabflux-tabpfn35-gpu` bundles its own libraries and needs no export.
- **Weights:** not part of this code; they carry their own licence, for
  non-commercial research and benchmarking. They download on first use: the
  3.5 weights after the licence acceptance, the v2.5 weights with `HF_TOKEN`.
- Full install instructions, the container included:
  `docs/getting-started/installation.md`.
