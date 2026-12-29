#!/usr/bin/env Rscript

# =============================================================================
# Installer of the R packages TabFlux needs (conda/install_r_packages.R)
# =============================================================================
# Why: TabFlux calls a few dozen CRAN packages (mlr3 and its extensions, the
#   learners, data handling, figures) and mlr3extralearners, which holds the
#   TabPFN learner and is not on CRAN. One script installs them for the image
#   and for a workstation, in the same versions: CRAN as it was on one day
#   (a dated snapshot), and mlr3extralearners at a fixed commit.
# Used by: the Dockerfile at image build (CRAN = the snapshot's ready-built
#   packages, INSTALL_SUGGESTS=1, CUDA=cpu, INSTALL_R_TORCH=1); by hand in
#   the tabflux-r conda environment (conda/README.md).
# Usage, from the project root, with the environment active:
#   Rscript conda/install_r_packages.R
#   CUDA=cpu INSTALL_R_TORCH=1 Rscript conda/install_r_packages.R   # for mlp
# Environment variables, all optional:
#   CRAN                   address of another CRAN repository (block 1)
#   INSTALL_SUGGESTS       "1": also every optional package of the packages
#                          in block 2, as in the image (block 4)
#   PIN_MLR3EXTRALEARNERS  "0": the current release of mlr3extralearners
#                          (block 7) instead of the fixed commits (block 6)
#   INSTALL_R_TORCH        "1": also libtorch, for mlp (block 8)
#   CUDA                   read by torch::install_torch() in block 8: "cpu" =
#                          the CPU build of libtorch, as in the image
# For the newest versions instead of the fixed ones:
#   CRAN=https://packagemanager.posit.co/cran/latest PIN_MLR3EXTRALEARNERS=0 \
#     Rscript conda/install_r_packages.R
# Packages already installed are left as they are, whatever their version,
# except the eight that block 6 always installs.
# =============================================================================

# ---- 1. CRAN repository -----------------------------------------------------
# Posit's package manager keeps CRAN as it was on each day. Installing from
# one fixed day gives the same package versions whenever it is done. Keep the
# date the same as CRAN_SNAPSHOT in the Dockerfile, so that image and
# workstation match.
# The Dockerfile sets the variable CRAN to the address of the same day's
# packages ready-built for its Ubuntu release. Without the variable the
# packages come as source code and are compiled here, up to eight at a time
# unless the R option Ncpus says otherwise.
# A repository set in ~/.Rprofile is not used: it would bring other versions.
cran_snapshot <- "2026-09-15"
cran_address <- Sys.getenv("CRAN", unset = "")
if (!nzchar(cran_address)) {
  cran_address <- paste0("https://packagemanager.posit.co/cran/", cran_snapshot)
}
options(repos = c(CRAN = cran_address))
if (is.null(getOption("Ncpus"))) {
  options(Ncpus = min(8, parallel::detectCores(), na.rm = TRUE))
}
message("Installing R packages from: ", cran_address)

# The packages of a list that are not installed yet.
not_installed <- function(packages) {
  installed <- vapply(packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
  packages[!installed]
}

# ---- 2. The CRAN packages to install ----------------------------------------
# The CRAN packages block 4 installs by name:
#   - the packages step 02 (scripts/steps/02_methods_and_libraries.R)
#     attaches: its base_pkgs list, mlr3fairness (with a protected
#     attribute, dataset.pta), mlr3torch (mlp) and reticulate (TabPFN);
#     parallel, also in base_pkgs, comes with R and is not in this list;
#   - used without being in base_pkgs: conflicted, R.utils (.csv.gz input),
#     digest, lgr, readr, stringr, yaml;
#   - the learners' own packages (xgboost; torch for mlp) and the installers
#     (pacman, remotes).
# Other CRAN packages TabFlux calls by name are not listed here: they arrive
# with the packages above (e.g. ggplot2, dplyr and rstudioapi with tidyverse,
# mlr3 with mlr3learners) or are installed in block 5 (glmnet, e1071, svglite,
# knitr, evaluate). When base_pkgs in step 02 changes, change this list too.
cran_packages <- c(
  "callr", "compositions", "conflicted", "data.table",
  "emoa", "factoextra", "fastVoteR",
  "digest", "FSelectorRcpp", "future", "future.apply", "iml", "jsonlite",
  "kknn", "lgr", "magrittr", "mlr3fairness", "mlr3filters", "mlr3fselect",
  "mlr3hyperband", "mlr3learners", "mlr3pipelines",
  "mlr3torch", "mlr3tuning", "mlr3viz", "pacman",
  "paradox", "parallelly", "patchwork", "progressr", "Rtsne", "ranger",
  "readr", "remotes", "reticulate", "R.utils", "scales", "smotefamily", "stabm",
  "stringr", "tidyverse", "torch",
  "xgboost", "yaml", "zCompositions"
)

# ---- 3. The packages that come with R ---------------------------------------
# R is normally installed together with fifteen "recommended" packages
# (Matrix, MASS, survival and others); conda-forge's R comes without them.
# They are installed here in the versions that came with R 4.5.3, as in the
# image: CRAN as it was on the day R 4.5.3 was released (another R version
# needs its own release day here). Where R has them, as in the image, nothing
# happens here.
r_release_snapshot <- "https://packagemanager.posit.co/cran/2026-03-11"
recommended_packages <- c(
  "boot", "class", "cluster", "codetools", "foreign", "KernSmooth", "lattice",
  "MASS", "Matrix", "mgcv", "nlme", "nnet", "rpart", "spatial", "survival"
)
missing_recommended <- not_installed(recommended_packages)
if (length(missing_recommended)) {
  install.packages(missing_recommended, repos = r_release_snapshot)
}

# ---- 4. Install the missing CRAN packages -----------------------------------
# Each package comes with the packages it cannot run without. With
# INSTALL_SUGGESTS=1 (the image) also with its optional ones ("Suggests"):
# about 220 more, which TabFlux does not use and some of which need Java or
# Rust to compile.
missing_packages <- not_installed(cran_packages)
if (length(missing_packages)) {
  with_suggests <- identical(Sys.getenv("INSTALL_SUGGESTS"), "1")
  install.packages(missing_packages, dependencies = if (with_suggests) TRUE else NA)
}

# ---- 5. Five packages without their optional ones ---------------------------
# TabFlux needs them too, but block 4 does not always bring them:
#   - glmnet and e1071 (the SVM): learners mlr3learners lists as optional;
#   - svglite: writes the SVG copies of the figures;
#   - evaluate and knitr: the step runner (scripts/tabflux_run_level.R)
#     records what each step prints and draws with evaluate (run_step() in
#     R/tabflux_runner_helpers.R); the report lays that out with knitr.
# Their own optional packages are never installed, not even in the image:
# knitr alone has many (rgl, magick, JuliaCall, tikzDevice and more), and
# TabFlux uses none of them.
other_packages <- c("e1071", "evaluate", "glmnet", "knitr", "svglite")
missing_other_packages <- not_installed(other_packages)
if (length(missing_other_packages)) {
  install.packages(missing_other_packages)
}

# Is everything there? install.packages() only warns when a package fails, a
# line that is easily lost among those of 300 others. Stop here, with the
# names, because the packages of block 6 need these.
still_missing <- not_installed(c(cran_packages, other_packages))
if (length(still_missing)) {
  stop("Not installed: ", paste(still_missing, collapse = ", "), ".\n",
       "If a download failed, run this script again: it goes on with what is missing. ",
       "Otherwise the reason is above, in the first line that starts with ERROR.", call. = FALSE)
}

# ---- 6. mlr3extralearners at fixed commits ----------------------------------
# mlr3extralearners (it holds the TabPFN learner) is not on CRAN, and neither
# are seven packages it needs, all from its developers, mlr-org. Each of the
# eight is installed at a fixed commit of its GitHub repository, for the same
# reason as the snapshot in block 1: a newer mlr3extralearners may need newer
# CRAN packages than the snapshot has, or train differently.
# PIN_MLR3EXTRALEARNERS=0 takes the current release instead (block 7), for an
# environment whose CRAN packages are the newest too.
pin_mlr3extralearners <- !identical(Sys.getenv("PIN_MLR3EXTRALEARNERS"), "0")

if (pin_mlr3extralearners) {
  # The eight packages and their commits, as installed in the TabFlux 1.6.0
  # image (the Version and RemoteSha fields of each installed DESCRIPTION
  # file; the version is in the comment). Listed in install order: each needs
  # only packages above it, or CRAN ones.
  pinned_mlr_org_packages <- c(
    ooplah            = "4d88a65d349ba524060229704adcee25ec7bf4f8",  # 0.2.0
    dictionar6        = "8c550ba46825c894c62b81f92e3e2d62c79cc7f2",  # 0.1.3
    set6              = "10ca8212b71c1e03aaed51fb98ab30ce17da3882",  # 0.2.6
    param6            = "82a11d441863bad20a5837ec63eff3b8f2bbbc6b",  # 0.2.4
    distr6            = "52ec317e549c234361eee139ca2e5aefd283690d",  # 1.8.4
    mlr3proba         = "327d0503b40b9373caa24d0326c1f8b2a5356415",  # 0.8.10
    mlr3cmprsk        = "fe2b200de6d819cb2623d7ee7e15ba969b7b02af",  # 0.0.6
    mlr3extralearners = "c512a293fe6d06af07898b0a742e446bdd23c5e8"   # 1.7.0
  )

  # Their CRAN dependencies, installed first: the Depends, Imports and
  # LinkingTo fields of the eight, without base R and without the eight
  # themselves. They come with their own dependencies from the repository of
  # block 1; most are there after block 4.
  mlr_org_cran_needs <- c(
    "checkmate", "cmprsk", "data.table", "ggplot2", "mlr3", "mlr3misc",
    "mlr3pipelines", "paradox", "R6", "Rcpp", "riskRegression", "survdistr",
    "survival", "withr"
  )
  missing_cran_needs <- not_installed(mlr_org_cran_needs)
  if (length(missing_cran_needs)) {
    install.packages(missing_cran_needs)
  }

  # Download each package's source at its commit, then install that file:
  #   - the address is GitHub's plain archive download, not its API, so the
  #     API's limit of 60 requests an hour without a token does not apply;
  #   - repos = NULL installs this file only: what it needs is there by now;
  #   - install.packages() only warns when an installation fails, so each
  #     package is checked right after, and the script stops (and the image
  #     build with it) if one is missing;
  #   - the warning "skipping pax global extended headers" for each file is
  #     harmless: GitHub writes the commit id into such a header, and R's own
  #     unpacking skips it.
  source_dir <- tempfile("mlr_org_sources_")
  dir.create(source_dir)
  for (pkg in names(pinned_mlr_org_packages)) {
    commit <- pinned_mlr_org_packages[[pkg]]
    url <- sprintf("https://github.com/mlr-org/%s/archive/%s.tar.gz",
                   pkg, commit)
    tarball <- file.path(source_dir, paste0(pkg, ".tar.gz"))
    message("Installing ", pkg, " from GitHub, commit ", commit)
    download.file(url, tarball, mode = "wb", quiet = TRUE)
    install.packages(tarball, repos = NULL, type = "source")
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Could not install ", pkg, " from ", url)
    }
  }
  unlink(source_dir, recursive = TRUE)
}

# ---- 7. mlr3extralearners, current release (PIN_MLR3EXTRALEARNERS=0) --------
# Only when mlr3extralearners is missing. mlr-org's r-universe is a package
# repository like CRAN that holds it and its non-CRAN dependencies, so one
# install.packages() call installs them all, without the GitHub API (in a
# conda environment as source code, compiled here like CRAN packages). If
# that fails, remotes installs the latest GitHub release with its optional
# packages. That route uses the GitHub API: 60 requests an hour without a
# token (remotes reads one from GITHUB_PAT or GITHUB_TOKEN).
if (!pin_mlr3extralearners &&
    !requireNamespace("mlr3extralearners", quietly = TRUE)) {
  ok <- tryCatch({
    install.packages("mlr3extralearners",
                     repos = c("https://mlr-org.r-universe.dev", getOption("repos")))
    requireNamespace("mlr3extralearners", quietly = TRUE)
  }, error = function(e) FALSE)
  if (!ok) {
    remotes::install_github("mlr-org/mlr3extralearners@*release",
                            upgrade = "never", dependencies = TRUE)
  }
}

# ---- 8. libtorch, for the mlp learner (INSTALL_R_TORCH=1) -------------------
# The torch R package (block 4) needs its back-end, libtorch, as a separate,
# large download; only the mlp learner uses it, and step 02 stops an mlp run
# without it. The CUDA variable picks the build: the image sets CUDA=cpu, as
# mlp trains on CPU only.
if (identical(Sys.getenv("INSTALL_R_TORCH", unset = "0"), "1")) {
  if (!torch::torch_is_installed()) {
    torch::install_torch()
  }
}

message("All R packages of TabFlux are installed.")
