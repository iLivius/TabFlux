# TabFlux container image: the build recipe for ghcr.io/ilivius/tabflux:1.7.0.
#
# Why one image: the workflow calls TabPFN, a Python model, from R through
# reticulate (the R package that runs Python). The image holds both sides,
# R 4.5.3 with its packages and Python with PyTorch and TabPFN, plus Quarto and
# the TabFlux code (about 12 GB unpacked, mostly PyTorch and its CUDA
# libraries), so no user has to connect an R setup to a separate Python one.
# Fixed versions: R, Quarto and every R and Python package (see each block), so
# a rebuild installs the same software. Not pinned: the Ubuntu packages
# (system libraries and Python itself), installed as they are on build day.
# GPU: PyTorch brings its own CUDA libraries, so the base image needs none;
# the host needs only the NVIDIA driver and the NVIDIA container toolkit for
# `docker run --gpus all`. Without --gpus the same image runs TabPFN on the
# CPU, much slower (section "GPU" of docs/getting-started/installation.md).
# Used by: .github/workflows/ci.yml (builds it for the tests and the cFMD smoke
# run, publishes it on a version tag) and .devcontainer/ (starts from it).
#
# Build:  docker build -t ghcr.io/ilivius/tabflux:1.7.0 .
#         (the published name, so every documented command runs this local
#         build unchanged)
# Run:    mkdir -p out ~/.cache/tabpfn
#         docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
#           -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
#           ghcr.io/ilivius/tabflux:1.7.0
#         This runs the cFMD demo; other runs are shown above CMD, at the end.
#         mkdir first, or Docker creates the mount folders owned by root;
#         --user makes the files in out/ yours; -e TABPFN_TOKEN passes the Prior
#         Labs API key exported in your shell (export TABPFN_TOKEN=... once);
#         the cache mount keeps TabPFN's weights; out/ receives the report, the
#         run folder and the cFMD download.

# Base image: rocker/r-ver fixes R (4.5.3, on Ubuntu 24.04 "noble") and points
# install.packages() at Posit's package manager, which serves CRAN packages
# precompiled for that Ubuntu release. They then arrive ready to use instead
# of being compiled against whatever libraries the build machine happens to
# have, a common reason why R environments cannot be reproduced.
FROM rocker/r-ver:4.5.3

# CRAN snapshot date: Posit's repository as it was on that day. The R packages
# block below makes it R's CRAN repository, so a rebuild at any later date
# installs the same package versions.
# The conda environments have the same versions. When one changes here, change
# it there too: this date and the release day of R in
# conda/install_r_packages.R; R (above), Quarto, torch and tabpfn (below) in
# the environment files in conda/.
ARG CRAN_SNAPSHOT=2026-09-15
ENV CRAN=https://packagemanager.posit.co/cran/__linux__/noble/${CRAN_SNAPSHOT}

# System libraries the R packages link against, Python 3, and the tools cmake,
# pandoc, git and curl (curl downloads Quarto below). From Ubuntu's archive, so
# they fit the base image; their versions are not pinned. The package lists
# are deleted afterwards to keep the image smaller.
RUN apt-get update && apt-get install -y --no-install-recommends \
      # python3-dev brings the shared Python library (libpython3.x.so) that
      # reticulate binds R to; the python3 program itself does not use it.
      # Without it the image builds, then fails at run time with "reticulate
      # can only bind to copies of Python built with '--enable-shared'":
      # misleading, as this Python is built that way and only the file is missing.
      python3 python3-pip python3-venv python3-dev \
      libxml2-dev libcurl4-openssl-dev libssl-dev libgit2-dev \
      libfontconfig1-dev libharfbuzz-dev libfribidi-dev \
      libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
      libglpk-dev libgsl-dev libuv1-dev libsodium-dev cmake pandoc git curl ca-certificates \
 && rm -rf /var/lib/apt/lists/*

# Python side, for TabPFN: a plain virtual environment in /opt/venv (no Conda)
# with torch, from PyTorch's own package server (its build for CUDA 12.9,
# cu129), and tabpfn, the package that runs the TabPFN model (TabFlux uses
# TabPFN 3.5 by default), both at fixed versions. conda/python_constraints.txt
# fixes the version of every package they pull in (numpy, scikit-learn, the
# CUDA libraries and the rest); with pip's -c option the file sets versions
# and installs nothing by itself. When torch or tabpfn changes here,
# regenerate that file as its header says.
ENV VIRTUAL_ENV=/opt/venv
RUN python3 -m venv $VIRTUAL_ENV
# PATH makes `python` and `pip` the venv's own. Step 02
# (scripts/steps/02_methods_and_libraries.R) and the wrapper
# (scripts/run_multi_tax_levels.R) look for TabPFN's Python in TABPFN_PYTHON
# when the config leaves runtime.tabpfn.python empty; RETICULATE_PYTHON serves
# R code that starts reticulate directly. On a workstation without these
# variables, the conda environment in runtime.tabpfn.env_name is used instead.
ENV PATH="$VIRTUAL_ENV/bin:$PATH" RETICULATE_PYTHON=$VIRTUAL_ENV/bin/python TABPFN_PYTHON=$VIRTUAL_ENV/bin/python
COPY conda/python_constraints.txt /tmp/python_constraints.txt
RUN pip install --no-cache-dir --extra-index-url https://download.pytorch.org/whl/cu129 \
      -c /tmp/python_constraints.txt torch==2.9.1 tabpfn==9.0.0 \
 && rm /tmp/python_constraints.txt

# R torch backend (libtorch and its R bridge, Lantern) for the `mlp` learner.
# INSTALL_R_TORCH=1 makes conda/install_r_packages.R (run below) download it;
# CUDA=cpu makes the torch package take the CPU build: ~740 MB instead of
# several GB, and no second CUDA runtime beside the one PyTorch loads for
# TabPFN. The MLP trains on CPU anyway (R/tabflux_training_helpers.R). mlp and
# TabPFN still cannot run in one R session: step 02 stops a config with both.
ENV CUDA=cpu INSTALL_R_TORCH=1

# R packages: conda/install_r_packages.R installs every package the workflow
# uses. The echo line writes the CRAN snapshot into R's start-up file
# (Rprofile.site) as R's CRAN repository; Ncpus makes R install packages on
# all cores in parallel. The install script reads the snapshot's address from
# the variable CRAN set above, so CRAN packages come as binaries. stopifnot()
# stops the build unless the echo line took effect: R's CRAN address must contain
# "packagemanager", which rocker's own setting (Posit's p3m.dev address) lacks.
COPY conda/install_r_packages.R /tmp/install_r_packages.R
# mlr3extralearners (the package with the TabPFN learner) and seven mlr-org
# packages it needs are not on CRAN. The install script builds these eight
# from their source code on GitHub, each at the fixed commit listed in the
# script, so they stay as fixed as the CRAN packages.
# INSTALL_SUGGESTS=1 makes it install the optional packages of the CRAN
# packages too. TabFlux does not need them; they keep the image's set of
# packages the same as in earlier releases.
ENV INSTALL_SUGGESTS=1
RUN echo "options(repos = c(CRAN = '${CRAN}'), Ncpus = parallel::detectCores())" >> /usr/local/lib/R/etc/Rprofile.site \
 && Rscript -e "stopifnot(grepl('packagemanager', getOption('repos')[['CRAN']]))" \
            -e "source('/tmp/install_r_packages.R')" \
 && rm /tmp/install_r_packages.R

# Quarto turns the report template (analysis/tabflux.qmd) into the HTML report.
# It is the linux-amd64 package: the image is built for x86-64 Linux only.
ARG QUARTO_VERSION=1.8.27
RUN curl -fsSL -o /tmp/quarto.deb "https://github.com/quarto-dev/quarto-cli/releases/download/v${QUARTO_VERSION}/quarto-${QUARTO_VERSION}-linux-amd64.deb" \
 && dpkg -i /tmp/quarto.deb && rm /tmp/quarto.deb

# The TabFlux code, in /work, the project root inside the image. Your own
# tables are not copied in (.dockerignore leaves input/ out of the build): they
# are mounted at run time. The cFMD configs download a public cFMD release at
# run time; the amplicon demo's tables ship in tests/data/metaflux_PRJNA562911/.
WORKDIR /work
COPY analysis/ analysis/
COPY R/ R/
COPY scripts/ scripts/
COPY tests/ tests/
COPY conda/ conda/
# The four shipped configs: config.yaml (template for your own data),
# config_cfmd_demo.yaml (the default run, see CMD), config_cfmd_category.yaml
# (the cFMD case study) and config_metaflux_demo.yaml (the amplicon demo). The
# three demo runs need no mounted config. The licence, notice, README,
# changelog and citation files come along.
COPY config.yaml config_cfmd_demo.yaml config_cfmd_category.yaml config_metaflux_demo.yaml LICENSE NOTICE README.md CHANGELOG.md CITATION.cff ./

# TabPFN stores its downloaded model weights here; the run command mounts a
# host folder at this path, so the download happens only once.
ENV TABPFN_MODEL_CACHE_DIR=/work/.cache/tabpfn
# A container has no browser. With TABPFN_NO_BROWSER=1 the tabpfn package does
# not try to open one for the licence acceptance: it relies on TABPFN_TOKEN
# and, when that is missing, stops at once with a message naming it.
ENV TABPFN_NO_BROWSER=1
# The mount points (out/, input/) and the weight cache. input/ stays empty in
# the image but must exist: the wrapper takes the folder holding config.yaml,
# R/, input/ and analysis/ as the project root, and stops if it finds none.
RUN mkdir -p /work/.cache/tabpfn /work/out /work/input

# Runs as any user: docker run --user "$(id -u):$(id -g)" makes the files in
# out/ belong to the caller, not to root. Every folder written at run time is
# therefore writable by all users: out/, the TabPFN cache, analysis/ (Quarto
# writes the report next to the template; the wrapper then moves it to out/)
# and input/ (a cFMD config that keeps the default input.cfmd.cache_dir,
# input/cfmd_cache, stores its cFMD download there). HOME is /tmp, writable by
# all, because an arbitrary user ID has no home folder here and TabPFN caches
# under HOME.
RUN chmod -R a+rwX /work/analysis /work/out /work/input /work/.cache
ENV HOME=/tmp

# Image labels (the standard org.opencontainers.image.* names), shown on
# GitHub's package page and by `docker inspect`. Without them the image keeps
# the base image's labels (rocker's title, authors, licence and source), and
# GitHub shows rocker's description as TabFlux's. They come last, so editing
# them never invalidates the cached build steps above. Update the version
# label with each release.
# TABFLUX_REVISION: the git commit the image is built from. The publish job in
# .github/workflows/ci.yml passes it; other builds get "local-build" unless they
# pass --build-arg TABFLUX_REVISION=<commit>.
ARG TABFLUX_REVISION=local-build
LABEL org.opencontainers.image.title="TabFlux" \
      org.opencontainers.image.description="Machine-learning classification of microbial community profiles, with grouped and nested evaluation: classic learners and TabPFN, in R/mlr3 and Quarto." \
      org.opencontainers.image.version="1.7.0" \
      org.opencontainers.image.revision="${TABFLUX_REVISION}" \
      org.opencontainers.image.source="https://github.com/iLivius/TabFlux" \
      org.opencontainers.image.documentation="https://ilivius.github.io/TabFlux/" \
      org.opencontainers.image.licenses="Apache-2.0" \
      org.opencontainers.image.authors="Livio Antonielli, Lukas Pucher" \
      org.opencontainers.image.vendor="AIT Austrian Institute of Technology" \
      org.opencontainers.image.base.name="docker.io/rocker/r-ver:4.5.3"

# Default command: the wrapper runs the public cFMD demo (config_cfmd_demo.yaml).
# Another run: put its command after the image name in the header's run command.
#
# Your own data: mount input/ and your config over the image's copies, and set
# output.dir: "/work/out" in that config. Relative paths in the config resolve
# against /work. Left empty, output.dir is /work itself, the image's own folder:
# with --user the run stops at once (step 03: /work is not writable for you);
# without --user the results stay in the container and --rm deletes them.
#   mkdir -p out ~/.cache/tabpfn
#   docker run --rm --gpus all --user "$(id -u):$(id -g)" -e TABPFN_TOKEN \
#     -v "$HOME/.cache/tabpfn:/work/.cache/tabpfn" -v "$PWD/out:/work/out" \
#     -v "$PWD/input:/work/input:ro" -v "$PWD/config.yaml:/work/config.yaml:ro" \
#     ghcr.io/ilivius/tabflux:1.7.0 Rscript scripts/run_multi_tax_levels.R config.yaml
# The cFMD case study and the amplicon demo ship with the image, so they need no
# config mount: end the header's run command with
#   Rscript scripts/run_multi_tax_levels.R config_cfmd_category.yaml
# or with config_metaflux_demo.yaml in place of the case-study config.
CMD ["Rscript", "scripts/run_multi_tax_levels.R", "config_cfmd_demo.yaml"]
