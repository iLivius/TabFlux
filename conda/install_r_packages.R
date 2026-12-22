#!/usr/bin/env Rscript

# =============================================================================
# Installer of the R packages TabFlux needs (conda/install_r_packages.R)
# =============================================================================
# Why: TabFlux calls a few dozen CRAN packages (mlr3 and its extensions, the
#   learners, data handling, figures) and mlr3extralearners, which holds the
#   TabPFN learner and is not on CRAN. One script installs them for the image
#   and for a workstation, so both get the same list of packages.
# Used by: the Dockerfile at image build (dated CRAN snapshot,
#   PIN_MLR3EXTRALEARNERS=1, CUDA=cpu, INSTALL_R_TORCH=1); by hand in the
#   tabflux-r conda environment (conda/README.md).
# Usage, from the project root, with the environment active:
#   Rscript conda/install_r_packages.R
#   CUDA=cpu INSTALL_R_TORCH=1 Rscript conda/install_r_packages.R   # for mlp
# Environment variables:
#   PIN_MLR3EXTRALEARNERS  "1": mlr3extralearners at fixed commits (block 6);
#                          otherwise its current release (block 7)
#   INSTALL_R_TORCH        "1": also libtorch, for mlp (block 8)
#   CUDA                   read by torch::install_torch() in block 8: "cpu" =
#                          the CPU build of libtorch, as in the image
#   CONDA_PREFIX           set by `conda activate`; turns on block 3 when R
#                          runs from that environment
# Packages already installed are left as they are, except the eight that
# block 6 always installs.
# =============================================================================

# ---- 1. CRAN repository -----------------------------------------------------
# Keep a repository the caller has set: the Dockerfile sets a dated Posit
# snapshot of precompiled Linux binaries, and replacing it would compile every
# package (about 500) from source, slowly and against the machine's own
# system libraries. With none set (empty, or "@CRAN@", R's placeholder for
# "no mirror chosen yet"), use the CRAN cloud mirror.
# A repos setting with no element named CRAN (a bare URL, or only an RSPM
# entry, e.g. from a ~/.Rprofile, which Rscript reads) also counts as "none
# set". Asking for repos[["CRAN"]] there would stop the script with
# "subscript out of bounds", so the name is checked first.
repos <- getOption("repos")
if ("CRAN" %in% names(repos)) {
  current_cran <- repos[["CRAN"]]
} else {
  current_cran <- NULL
}
if (is.null(current_cran) || identical(current_cran, "@CRAN@") || !nzchar(current_cran)) {
  options(repos = c(CRAN = "https://cloud.r-project.org"))
}
message("Installing R packages from: ", getOption("repos")[["CRAN"]])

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
# with the packages above (e.g. ggplot2 and dplyr with tidyverse, mlr3 with
# mlr3learners), are installed in block 5 (knitr, evaluate), or are optional,
# used only when installed (svglite, for SVG copies of figures; rstudioapi).
# glmnet and e1071 (the SVM) are absent on purpose: mlr3learners lists them
# as optional packages ("Suggests"), which dependencies = TRUE in block 4
# installs with it. When base_pkgs in step 02 changes, change this list too.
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

# ---- 3. kknn, smotefamily and igraph from conda-forge (conda only) ----------
# install_conda_r_packages(): installs conda-forge packages (r-<name>, from
# conda_r_package_map below) into the active conda environment, when R runs
# from it, leaving the packages already there unchanged (--freeze-installed).
# Does nothing and returns FALSE outside a conda environment (CONDA_PREFIX
# unset, as in the image), without a conda program, or when this R is not the
# environment's own R. A failed install only warns: block 4 then installs the
# packages from CRAN.
install_conda_r_packages <- function(packages) {
  conda_prefix <- Sys.getenv("CONDA_PREFIX", unset = "")
  conda_exe <- Sys.getenv("CONDA_EXE", unset = Sys.which("conda"))

  if (!nzchar(conda_prefix) || !nzchar(conda_exe) || !length(packages)) {
    return(invisible(FALSE))
  }

  # Use conda only when this R is the active environment's own R. Conda puts
  # an environment's R in <environment>/lib/R, so going two folders up from
  # R.home() (the folder this R runs from) gives the environment it belongs
  # to. If, say, the system R runs while conda's base environment is active,
  # the packages would go into base, which this R never reads. The folders
  # must match exactly: every environment sits inside base's folder
  # (<base>/envs/<name>), so a "starts with" test would let base through.
  # Returning FALSE leaves the packages to the CRAN install in block 4.
  r_environment <- normalizePath(dirname(dirname(R.home())), winslash = "/")
  active_environment <- normalizePath(conda_prefix, winslash = "/", mustWork = FALSE)
  if (!identical(r_environment, active_environment)) {
    message(
      "This R is not the active conda environment's own R (CONDA_PREFIX = ",
      conda_prefix, "), so conda is not used; these packages will come ",
      "from CRAN instead."
    )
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

# kknn (the k-nearest-neighbours learner) and smotefamily (oversampling of
# the smaller class, preprocessing.smote) both need igraph, compiled code
# linked to system libraries; conda-forge serves the three ready-built.
# tabflux-r.yml lists them, so in an environment made from it nothing
# happens here.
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

# ---- 4. Install the missing CRAN packages -----------------------------------
# After block 3, so what conda-forge has just supplied counts as installed.
# dependencies = TRUE also installs the optional packages ("Suggests") of each
# one, the learner back-ends of mlr3learners among them.
missing_packages <- cran_packages[!vapply(
  cran_packages,
  requireNamespace,
  quietly = TRUE,
  FUN.VALUE = logical(1)
)]

if (length(missing_packages)) {
  install.packages(missing_packages, dependencies = TRUE)
}

# ---- 5. evaluate and knitr, for the step runner and the report --------------
# The step runner (scripts/tabflux_run_level.R) records what each step prints
# and draws with evaluate (run_step() in R/tabflux_runner_helpers.R); the
# report lays that out with knitr. Both usually arrive in block 4 (knitr
# through tidyverse, evaluate with knitr), so this call only makes sure. No
# dependencies = TRUE here: it would add every optional package of knitr (rgl,
# magick, JuliaCall, tikzDevice and more), which TabFlux never uses and which
# would only make the image bigger.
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

# ---- 6. mlr3extralearners at fixed commits (PIN_MLR3EXTRALEARNERS=1) --------
# mlr3extralearners (it holds the TabPFN learner) is not on CRAN, and neither
# are seven packages it needs, all from its developers, mlr-org. Two ways to
# install them, chosen by PIN_MLR3EXTRALEARNERS:
#   - "1", set by the Dockerfile: each of the eight at a fixed commit of its
#     GitHub repository (this block). The image takes every CRAN package from
#     a dated snapshot, so these eight must not move either: a newer
#     mlr3extralearners may need newer CRAN packages than the snapshot has,
#     or train differently.
#   - anything else, e.g. in a conda environment, whose CRAN packages are
#     current: the current release from mlr-org's r-universe, which fits
#     today's CRAN packages (block 7).
pin_mlr3extralearners <- identical(Sys.getenv("PIN_MLR3EXTRALEARNERS"), "1")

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
  # block 1 (the snapshot, in the image); most are there after block 4.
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

# ---- 7. mlr3extralearners, current release (PIN_MLR3EXTRALEARNERS not 1) ----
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

message("R package bootstrap completed for the active Conda environment.")
