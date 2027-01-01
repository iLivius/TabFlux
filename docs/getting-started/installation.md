# Installation

**What this page covers.** Three ways to install TabFlux (the container image run with
`docker run`, the default; the same image as a VS Code dev container; two conda environments)
and, when TabPFN is among the learners, the one-time, licensed download of its weights that
all routes share.

**The problem.** A run needs R with about 300 packages, Python with PyTorch and TabPFN
(called from R through `reticulate`), and Quarto. Package repositories change daily, so the
same code installed a month apart can give other numbers; in one study, 74 % of R files
deposited with research data failed on their first run in a clean environment
([Trisovic et al. 2022](https://doi.org/10.1038/s41597-022-01143-6)). TabPFN's weights are a
separate, licensed download, and TabPFN is much slower without a GPU.

**How TabFlux handles it.** One image fixes the versions of R, Python, Quarto and every
package ([Sandve et al. 2013](https://doi.org/10.1371/journal.pcbi.1003285);
[Boettiger 2015](https://doi.org/10.1145/2723872.2723882);
[What the image pins](#what-the-image-pins)): report numbers from it, with its version tag.
The conda environments have the same package versions, but compile the R packages on your
machine, so their numbers can differ slightly. The weights stay in one folder on your machine
that every route reads ([TabPFN weights](#tabpfn-weights)).

**Table 1.** The three routes: same code, different sources of R and Python.

| route | what you need | software versions | GPU (optional) | use it for | details |
|---|---|---|---|---|---|
| `docker run` (default) | Docker, set up by an administrator; an x86-64 Linux machine | fixed: the image's (Table 3) | NVIDIA driver and NVIDIA Container Toolkit | whole runs; numbers you report | [Container](#container-recommended) |
| dev container | the same, plus a checkout of the repository and VS Code with the Dev Containers extension | fixed: the same image | as above | the 19 steps by hand | [Step by step](interactive.md#vs-code-in-the-container) |
| conda | conda on x86-64 Linux; no administrator rights | fixed: the image's, compiled on your machine (Table 3) | NVIDIA driver (PyTorch brings its own CUDA) | machines without Docker; RStudio, RStudio Server, Positron | [Conda](#conda) |

## Container (recommended)

`docker run` downloads the release image from GitHub's container registry on first use; no
source code or build is needed. Export your Prior Labs API key
(`export TABPFN_TOKEN=<your key>`; [TabPFN weights](#tabpfn-weights)), then:

```bash
mkdir -p out ~/.cache/tabpfn
docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
  -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
  ghcr.io/ilivius/tabflux:1.8.0
```

<figure markdown="span">
  ![Diagram: folders and settings on your computer (left) joined by arrows, labelled with the docker run options, to the matching paths in the TabFlux container (right); at the top the three downloads and when each happens.](../assets/diagrams/docker-run.svg){ width="720" loading=lazy }
  <figcaption>Figure 1. What one <code>docker run</code> connects: folders and settings on
  your computer (left), where each appears in the container (right), and the option on each
  arrow. Two-headed arrows: read-write mounts for the results (<code>out/</code>) and the
  TabPFN weights (<code>~/.cache/tabpfn/</code>); dashed: read-only mounts, only for your own
  data and config. Top: the three downloads and when each happens; bottom right: what the
  image holds. TabFlux 1.8.0. Table 2 says what goes wrong without each part.</figcaption>
</figure>

**Table 2.** Each part of the command, and what happens without it.

| part | what it does | without it |
|---|---|---|
| `mkdir -p out ~/.cache/tabpfn` | creates both mount folders as your user | Docker creates them as root; the container cannot write into them ([fix](../troubleshooting.md#container-outputs-are-owned-by-root)) |
| `--rm` | deletes the container after the run | the stopped container stays on disk until `docker rm` |
| `--gpus all` | gives the container the GPU (needs the NVIDIA Container Toolkit) | TabPFN runs on the CPU, much slower ([GPU](#gpu)) |
| `--user "$(id -u):$(id -g)"` | runs the container as your user | files in `out/` belong to root; changing or deleting them needs administrator rights |
| `-e TABPFN_TOKEN` | passes the Prior Labs key | step 02 stops within seconds if the TabPFN-3.5 weights are not cached |
| `-v "$HOME/.cache/tabpfn:/work/.cache/tabpfn"` | keeps the TabPFN weights on your disk | `--rm` deletes the 876 MB download; every run repeats it |
| `-v "$PWD/out:/work/out"` | reports, run folders and the cFMD download land in `out/` | `--rm` deletes them |
| `ghcr.io/ilivius/tabflux:1.8.0`, no command after it | the image, by version tag; default command: the [cFMD demo](quick-start.md) (`Rscript scripts/run_multi_tax_levels.R config_cfmd_demo.yaml`) | - |

- Rootless Docker or Podman: leave `--user` out; there the container's root is your own user.
- Docker access through the `docker` group amounts to root rights.
- The image is built for x86-64 Linux (`linux/amd64`) only: on ARM, Apple Silicon included,
  it runs only under slow emulation and without a GPU.
- Quote the version tag, never `latest`, in anything you publish: `latest` moves with every
  release.

A check without a demo run (seconds, CPU; ends with `All config-helper tests passed.`):

```bash
docker run --rm ghcr.io/ilivius/tabflux:1.8.0 Rscript tests/test_config_helpers.R
```

To build the image yourself, tag it with the published name, which every command here uses:

```bash
git clone https://github.com/iLivius/TabFlux.git && cd TabFlux
docker build -t ghcr.io/ilivius/tabflux:1.8.0 .
```

### What the image pins

**Table 3.** What the image fixes and how, and what the conda environments have.

| component | image 1.8.0 | fixed by | conda route |
|---|---|---|---|
| base system | Ubuntu 24.04, from `rocker/r-ver:4.5.3` | the base image's tag (not its digest) | your system |
| R | 4.5.3 | the base image | 4.5.3 (`conda/tabflux-r.yml`) |
| CRAN packages | Posit package manager binaries, snapshot of 2026-09-15 | `CRAN_SNAPSHOT` in the Dockerfile | the same snapshot, compiled on your machine; only the packages TabFlux needs, without their optional ones |
| `mlr3extralearners` (the TabPFN wrapper) and seven mlr-org packages it needs that are not on CRAN | fixed GitHub commits | `conda/install_r_packages.R` | the same commits |
| R torch backend (libtorch), for `mlp` | CPU build, installed | `CUDA=cpu INSTALL_R_TORCH=1` | only with `INSTALL_R_TORCH=1` ([Conda](#conda)) |
| Python | 3.12, in `/opt/venv` | the base system | per TabPFN environment (Table 5); also 3.12.3 in `tabflux-r`, only for the scripts in `tools/` |
| PyTorch, `tabpfn` | 2.9.1 (CUDA 12.9 build), 9.0.0 | named in the Dockerfile | per TabPFN environment (Table 5) |
| other Python packages | fixed versions | `conda/python_constraints.txt` | the same versions; TabPFN v2.5 has its own list, `conda/python_constraints_tabpfn25.txt` |
| Quarto | 1.8.27 | `QUARTO_VERSION` in the Dockerfile | 1.8.27 (`conda/tabflux-r.yml`) |
| system libraries | Ubuntu's, as on the day of the build | not fixed | conda-forge's; the main ones fixed in `conda/tabflux-r.yml` |

Fixed versions let a later rebuild install the same software
([Nüst et al. 2020](https://doi.org/10.1371/journal.pcbi.1008316)); the Ubuntu libraries are
not fixed, so a local build can differ slightly from the published image.
Why the container comes first: [Container and seeds](../rationale.md#container-and-seeds);
package versions: [Citation](../about/citation.md).

### GPU

`--gpus all` needs the
[NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html)
on the host and an NVIDIA driver recent enough for CUDA 12.9 (the image's PyTorch brings its
own CUDA). Only TabPFN uses the GPU (`mlp` is fixed to
the CPU, the other learners use none), so `--gpus all` matters only when `tabpfn` is in
`methods.pick`.

Step 02 prints the device TabPFN will use (console and report):
`TabPFN device: GPU (1 visible)`, or `TabPFN device: CPU (torch finds no usable GPU; …)` (no
`--gpus all`, no Container Toolkit, or a driver too old for the image's CUDA build). To check
beforehand (prints `True`):

```bash
docker run --rm --gpus all ghcr.io/ilivius/tabflux:1.8.0 python -c "import torch; print(torch.cuda.is_available())"
```

On a CPU, start from a smaller run ([Smaller and faster](quick-start.md#smaller-and-faster));
SHAP on TabPFN calls it once per explained sample
([Cost, and how to bound it](../workflow/importance.md#cost-and-how-to-bound-it)).

### TabPFN weights

They download on first use into `/work/.cache/tabpfn`, beside `out/`, not inside it. The
TabPFN-3.5 download needs a one-time licence acceptance on a Prior Labs account: log in (or
register) at <https://platform.priorlabs.ai> (`tabpfn`'s messages still name
ux.priorlabs.ai, which leads there), accept the TabPFN-3.5 licence under **Licenses**, then
create a key under **API Keys** and put it in `TABPFN_TOKEN`. The site shows a key only
once, when it is made, and asks when it should expire (default: 30 days). An expired key
fails like a wrong one; create a new one. A container cannot open a browser, so the image
sets `TABPFN_NO_BROWSER=1` and `tabpfn` checks the acceptance through the key. With the
weights cached, no key is needed. Their licence is separate from this code's: testing,
evaluation and non-commercial research ([licensing](../about/licensing.md)).

Step 02 checks the weights before reading any data, for example
`TabPFN v3.5 weights: found in the model cache; no key needed.` With no cached weights, no
key and `TABPFN_NO_BROWSER` set (as in the container), it stops: pass the key, or mount the
folder that holds the weights at `/work/.cache/tabpfn`. A wrong key, a licence not yet
accepted or no network fail later, at TabPFN's first fit in step 13
([TabPFN](../troubleshooting.md#tabpfn)).

**Table 4.** Where each route reads the Prior Labs key and keeps the weights. All three use
`~/.cache/tabpfn` on your machine, so one download serves them all.

| route | the key | the weights |
|---|---|---|
| `docker run` | `-e TABPFN_TOKEN`; a key file in the mounted cache is not read (the image sets `HOME=/tmp`, and `tabpfn` looks for the file under the home folder) | `~/.cache/tabpfn`, mounted at `/work/.cache/tabpfn` |
| dev container | `TABPFN_TOKEN`, when set where VS Code starts the container; or, dependably, the file `~/.cache/tabpfn/auth_token` on the Docker machine or the repository's `.Renviron` (read by step 02 as `/work/.Renviron`) | `~/.cache/tabpfn` on the Docker machine, mounted in the container user's home |
| conda (TabPFN-3.5 environment) | `TABPFN_TOKEN` in `~/.Renviron`, the repository's `.Renviron` or the shell, or the file `~/.cache/tabpfn/auth_token` | `~/.cache/tabpfn` (`$XDG_CACHE_HOME/tabpfn` when set) |

The conda row holds for `tabpfn` 9.0.0; the v2.5 environment (6.0.6) was not checked. The key
file: [TabPFN-3.5 weights](interactive.md#tabpfn-35-weights).

## Conda

`tabflux-r` holds R, the R packages and Quarto, and a Python for the helper scripts in
`tools/`. A TabPFN environment, one per TabPFN generation, holds Python, PyTorch and
`tabpfn`, reached through `reticulate`. A run without `tabpfn` needs only `tabflux-r`. `mlp`
(R torch) and `tabpfn` (PyTorch) cannot be picked in the same run: step 02 stops
([Learners and tuning](../workflow/learners.md)).

```bash
conda env create -f conda/tabflux-r.yml            # R, Quarto, compilers
conda activate tabflux-r                           # the next lines install into it
Rscript conda/install_r_packages.R                 # R packages, compiled here (about 15 minutes)
CUDA=cpu INSTALL_R_TORCH=1 Rscript conda/install_r_packages.R   # libtorch, only for the mlp learner
conda env create -f conda/tabflux-tabpfn35-gpu.yml # TabPFN-3.5, the default
conda env create -f conda/tabflux-tabpfn-gpu.yml   # TabPFN v2.5, only for model_version: v2.5
```

These files fix the versions (Table 3). `install_r_packages.R` leaves a package that is
already installed as it is, except `mlr3extralearners` and seven packages it needs, which it
always installs again: to update an environment made with TabFlux 1.7.0 or earlier, remove it
(`conda env remove -n tabflux-r`) and create it again. Run by an R other than the
environment's own (such as an RStudio Server's system R), the script installs the same
package versions into that R. The exact versions are for x86-64 Linux; `conda/README.md` says
what to change on macOS or ARM Linux.

The demo configs write to `/work/out` (cFMD cache: `/work/out/cfmd_cache`), paths that exist
only in the container: on a workstation, copy the config and change `output.dir` and
`input.cfmd.cache_dir` ([Step by step](interactive.md#rstudio-rstudio-server-positron)).
Point the workflow at the Python environment through `runtime.tabpfn` in the config or the
`TABPFN_*` variables; a non-empty config value wins
([`runtime.tabpfn`](../reference/configuration.md#runtimetabpfn)).

!!! warning "Report numbers from the container"

    The conda environments have the image's package versions, but not its compilers and
    system libraries (Table 3), so a number can differ slightly. Develop with conda; report
    numbers from the published image, the layer that fixes the whole stack
    ([Grüning et al. 2018](https://doi.org/10.1016/j.cels.2018.03.014)).

### TabPFN variables and weights

A wrapper run should not wait for a browser, so a TabPFN-3.5 install needs two lines in
`~/.Renviron` (template: `.Renviron.example`): `TABPFN_TOKEN=<your key>` and
`TABPFN_NO_BROWSER=1`; the v2.5 weights also need `HF_TOKEN=hf_…`. Exporting them in the
shell you start R or the wrapper from works too; for a container run, pass the key with
`docker run -e TABPFN_TOKEN`. A `.Renviron` in the repository folder works as well, on a
workstation and in the dev container (as `/work/.Renviron`): step 02 reads `~/.Renviron`
and then that file (its lines win) before it chooses the Python and the model version, and
passes what it read on to the TabPFN fits. Git and the image build leave `.Renviron` out,
so the key is neither committed nor copied into an image.

Step 02 looks for the environment named in `runtime.tabpfn.env_name`
(`tabflux-tabpfn35-gpu` in every shipped config). With `runtime.tabpfn.conda_root` and
`TABPFN_CONDA_ROOT` empty, it looks for conda through `CONDA_EXE`, then `conda` on the
`PATH`, then `reticulate`, and takes the installation that holds that environment.
Micromamba sets none of these: give its root (`MAMBA_ROOT_PREFIX`) in `conda_root` or
`TABPFN_CONDA_ROOT`, or the environment's full path in `env_name`. All variables and when
each is read: [Environment variables](../reference/configuration.md#environment-variables).

**Table 5.** The two TabPFN generations, chosen in `runtime.tabpfn`. In the container one
Python, with `tabpfn` 9.0.0, serves both.

| `model_version` | conda environment (file) | Python; PyTorch; `tabpfn` | weights | the first download needs |
|---|---|---|---|---|
| `v3.5` (every shipped config) | `tabflux-tabpfn35-gpu` (`conda/tabflux-tabpfn35-gpu.yml`) | 3.12; 2.9.1 pip wheel (CUDA 12.9); 9.0.0 | Hugging Face `Prior-Labs/tabpfn_3_5`: `tabpfn-v3.5-20260909.safetensors`, 876 MB | the Prior Labs licence acceptance; `TABPFN_TOKEN` in a run that cannot open a browser |
| `v2.5` | `tabflux-tabpfn-gpu` (`conda/tabflux-tabpfn-gpu.yml`) | 3.10; 2.9.1 conda-forge build (CUDA 12.9, MKL); 6.0.6 | Hugging Face `Prior-Labs/tabpfn_2_5`; default classifier 43 MB | `HF_TOKEN` (TabFlux stops without it); in the container (`tabpfn` 9.0.0) also the Prior Labs acceptance |

The fixed TabPFN settings of each generation: [Learners and tuning](../workflow/learners.md).

!!! warning "conda-forge PyTorch and the loader path"

    The v2.5 environment's conda-forge PyTorch finds its MKL libraries only through
    `LD_LIBRARY_PATH`. The wrapper sets it; to run the step files by hand with this
    environment, export it in the shell you start R or the editor from:
    `export LD_LIBRARY_PATH="$LD_LIBRARY_PATH:$(conda info --base)/envs/tabflux-tabpfn-gpu/lib"`
    ([details](../troubleshooting.md#tabpfn)). The container needs none of this.

## Downloads and disk space

**Table 6.** What TabFlux downloads and writes, and how much disk each takes (decimal units:
1 GB = 1,000 MB).

| item | size | downloaded or written | stored in | needs |
|---|---:|---|---|---|
| the image | 6.5 GB to download, 12.4 GB on disk | first `docker run` or `docker pull` | Docker's storage | - |
| TabPFN-3.5 weights | 876 MB | first TabPFN fit | `~/.cache/tabpfn` | the Prior Labs key |
| TabPFN v2.5 weights (default classifier) | 43 MB | first fit with `model_version: v2.5` | the same folder | `HF_TOKEN` (container: also the Prior Labs key) |
| cFMD v1.3.2 profiles and metadata | 5.3 MB (cFMD demo, 18 datasets) to 14.3 MB (all 107) | first cFMD run | `out/cfmd_cache/` (`input.cfmd.cache_dir`) | network; one GitHub API call per taxonomic level (60 an hour without `GITHUB_TOKEN`) |
| amplicon demo tables | none: in the image | - | `tests/data/metaflux_PRJNA562911/` | - |
| one run: report + run folder | amplicon demo 6.2 MB + 88 MB; cFMD demo 8.3 MB + 74 MB; cFMD case study 12 MB + 557 MB | every run | `output.dir` (`out/` in the container) | - |

Run sizes: amplicon demo (PRJNA562911, genus), cFMD demo and cFMD case study (cFMD v1.3.2,
SGB), TabFlux 1.7.0. A run grows with samples, learners and outer folds.

## Running without network

With the image on the machine and both caches of Table 6 filled, add `--network none` to
`docker run`; step 02 then reports `TabPFN v3.5 weights: found in the model cache; no key needed.`
When GitHub cannot be reached and the chosen cFMD datasets are cached, step 03 says so and
uses the cached files. On the conda route, step 02 needs the network for any R package still
missing.

## References

1. Boettiger C (2015). An introduction to Docker for reproducible research. *ACM SIGOPS
   Operating Systems Review* 49(1):71–79. <https://doi.org/10.1145/2723872.2723882>
2. Grüning B, Chilton J, Köster J, Dale R, Soranzo N, et al. (2018). Practical
   computational reproducibility in the life sciences. *Cell Systems* 6(6):631–635.
   <https://doi.org/10.1016/j.cels.2018.03.014>
3. Nüst D, Sochat V, Marwick B, Eglen SJ, et al. (2020). Ten simple rules for writing
   Dockerfiles for reproducible data science. *PLoS Computational Biology*
   16(11):e1008316. <https://doi.org/10.1371/journal.pcbi.1008316>
4. Sandve GK, Nekrutenko A, Taylor J, Hovig E (2013). Ten simple rules for reproducible
   computational research. *PLoS Computational Biology* 9(10):e1003285.
   <https://doi.org/10.1371/journal.pcbi.1003285>
5. Trisovic A, Lau MK, Pasquier T, Crosas M (2022). A large-scale study on research code
   quality and execution. *Scientific Data* 9:60.
   <https://doi.org/10.1038/s41597-022-01143-6>
