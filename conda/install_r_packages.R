#!/usr/bin/env Rscript

# Install the R packages used by the TabFlux workflow into the active Conda
# environment. This keeps project dependencies isolated from the main system.

# Respect a repository the caller has already chosen. The container sets a
# date-pinned Posit repository that serves PRECOMPILED Linux binaries; hard
# coding the CRAN source mirror here would override it and rebuild ~540
# packages from source, which is both slow and the reason R environments break
# on machines with different system libraries. "@CRAN@" is R's placeholder for
# "no mirror chosen yet".
current_cran <- getOption("repos")[["CRAN"]]
if (is.null(current_cran) || identical(current_cran, "@CRAN@") || !nzchar(current_cran)) {
  options(repos = c(CRAN = "https://cloud.r-project.org"))
}
message("Installing R packages from: ", getOption("repos")[["CRAN"]])

# The CRAN packages the workflow calls by name: the ones step 02 attaches (the
# base_pkgs list in scripts/steps/02_methods_and_libraries.R, apart from base
# R's parallel; plus mlr3fairness when a protected attribute is set, mlr3torch
# for the MLP and reticulate for TabPFN), the ones the step files, R/ helpers
# and scripts use without listing them there (conflicted, R.utils for .csv.gz
# input, digest, lgr, readr, stringr, yaml), the learners' own packages
# (xgboost, torch) and the installers (pacman, remotes). The other learner
# back-ends (glmnet; e1071 for the SVM) are not listed: mlr3learners names them
# as optional packages ("Suggests"), and dependencies = TRUE below installs
# those along with it. evaluate and knitr, which the step runner needs, are
# installed further down, in a call of their own.
# Keep this list and base_pkgs in step when a package is added or dropped.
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

install_conda_r_packages <- function(packages) {
  conda_prefix <- Sys.getenv("CONDA_PREFIX", unset = "")
  conda_exe <- Sys.getenv("CONDA_EXE", unset = Sys.which("conda"))

  if (!nzchar(conda_prefix) || !nzchar(conda_exe) || !length(packages)) {
    return(invisible(FALSE))
  }

  message(
    "Installing compiled R dependencies from conda-forge into the active env: ",
    paste(packages, collapse = ", ")
  )

  status <- system2(
    conda_exe,
    c("install", "-y", "--freeze-installed", "-p", conda_prefix, "-c", "conda-forge", packages)
  )

  if (!identical(status, 0L)) {
    warning(
      "Conda installation failed for: ",
      paste(packages, collapse = ", "),
      ". Falling back to CRAN where possible."
    )
    return(invisible(FALSE))
  }

  invisible(TRUE)
}

conda_r_package_map <- c(
  igraph = "r-igraph",
  kknn = "r-kknn",
  smotefamily = "r-smotefamily"
)

missing_conda_r_packages <- names(conda_r_package_map)[!vapply(
  names(conda_r_package_map),
  requireNamespace,
  quietly = TRUE,
  FUN.VALUE = logical(1)
)]

if (length(missing_conda_r_packages)) {
  install_conda_r_packages(unname(conda_r_package_map[missing_conda_r_packages]))
}

missing_packages <- cran_packages[!vapply(
  cran_packages,
  requireNamespace,
  quietly = TRUE,
  FUN.VALUE = logical(1)
)]

if (length(missing_packages)) {
  install.packages(missing_packages, dependencies = TRUE)
}

# evaluate and knitr, for the step runner (R/tabflux_runner_helpers.R): it
# records what each step prints and draws with evaluate, and lays that out in
# the report with knitr, as Quarto does for a chunk. Both normally arrive with
# the packages above (knitr comes with tidyverse, evaluate with knitr), so this
# call usually installs nothing; it only makes sure they are there. They get a
# call of their own, WITHOUT dependencies = TRUE: that option would also
# install every optional package ("Suggests") the two name - for knitr that
# includes rgl, magick, JuliaCall and tikzDevice - which the runner never uses
# and which would only make the image bigger.
runner_packages <- c("evaluate", "knitr")
missing_runner_packages <- runner_packages[!vapply(
  runner_packages,
  requireNamespace,
  quietly = TRUE,
  FUN.VALUE = logical(1)
)]

if (length(missing_runner_packages)) {
  install.packages(missing_runner_packages)
}

# mlr3extralearners (the TabPFN wrapper) is not on CRAN, and neither are seven
# packages it needs, all from its developers, mlr-org. Two ways to install them:
#
# - The Docker image (its Dockerfile sets PIN_MLR3EXTRALEARNERS=1): each of the
#   eight at a fixed commit of its GitHub repository, the code the 1.6.0 image
#   had. The image takes every CRAN package from a dated snapshot, so these
#   eight must not change either: a newer mlr3extralearners may need newer
#   CRAN packages than the snapshot has, or train differently.
# - Anywhere else, e.g. a conda environment, which takes CRAN packages as they
#   are today: the current builds from mlr-org's r-universe, which fit today's
#   CRAN packages (see the r-universe block further down).
pin_mlr3extralearners <- identical(Sys.getenv("PIN_MLR3EXTRALEARNERS"), "1")

if (pin_mlr3extralearners) {
  # The eight packages and their commits, read from the 1.6.0 image (the
  # Version and RemoteSha fields of each installed DESCRIPTION file; the
  # version is in the comment). They are listed in install order: each needs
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

  # The CRAN packages the eight need: their Depends, Imports and LinkingTo
  # fields, without base R and without the eight themselves. They come first,
  # with their own dependencies, from the CRAN repository already set (the
  # snapshot, in the image); most were installed above.
  mlr_org_cran_needs <- c(
    "checkmate", "cmprsk", "data.table", "ggplot2", "mlr3", "mlr3misc",
    "mlr3pipelines", "paradox", "R6", "Rcpp", "riskRegression", "survdistr",
    "survival", "withr"
  )
  missing_cran_needs <- mlr_org_cran_needs[!vapply(
    mlr_org_cran_needs,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )]
  if (length(missing_cran_needs)) {
    install.packages(missing_cran_needs)
  }

  # Download each package's source code at its commit, then install that file.
  # The address is GitHub's plain archive download, not its API, so the API's
  # limit of 60 requests an hour without a token does not apply. repos = NULL
  # means "install this file only": everything it needs is installed by now.
  # install.packages() only warns when an installation fails, so each package
  # is checked right after, and the script stops (and the image build with it)
  # if one is missing. The warning "skipping pax global extended headers" for
  # each file is harmless: GitHub writes the commit id into such a header,
  # and R's own unpacking skips it.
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

# The r-universe way, used when PIN_MLR3EXTRALEARNERS is not 1. r-universe
# serves mlr3extralearners (and its dependencies) the same way CRAN does, so
# install.packages() can fetch a build instead of compiling a GitHub checkout;
# remotes::install_github stays as the fallback when r-universe is unreachable.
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

# Install the torch backend only when explicitly requested. Most workflows in
# this repository do not need it, and it is a larger download.
if (identical(Sys.getenv("INSTALL_R_TORCH", unset = "0"), "1")) {
  if (!torch::torch_is_installed()) {
    torch::install_torch()
  }
}

message("R package bootstrap completed for the active Conda environment.")
