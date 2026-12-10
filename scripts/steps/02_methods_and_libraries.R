# =============================================================================
# Step 02 of 19: Methods and Libraries
# =============================================================================
# Report section "Methods and Libraries". This code was the chunk "sourcing pkgs"
# of the former notebook analysis/tabflux.qmd; it is copied below unchanged,
# apart from two messages, reworded so they no longer speak of the notebook or
# of rendering; an addition for dataset.pta: new last lines have mlr3's
# parallel workers (the extra R processes that run tuning fits at the same
# time) load mlr3fairness, and the comment where mlr3fairness joins the
# packages says so; parallelly, added to the attached packages (base_pkgs)
# with a line in the comment above them, for step 03's count of the cores this
# R process may use; and the three places that printed paths of the machine
# into the report, with the comments above them: "Config source:" now gives
# the config file's name only, "Using TabPFN env:" the environment's name
# only, and the Python set-up shows the versions of Python, numpy, the tabpfn
# package and the TabPFN model, instead of reticulate's py_config() listing
# with the paths of the interpreter and its libraries.
#
# What it is for
#   Gets the R session ready for modelling: reads the config, keeps the classifiers
#   it picks ("learners", mlr3's word for a model type), loads the R packages and the
#   project's helper functions and, for TabPFN (a pre-trained model that exists only
#   in Python), connects R to the Python environment that holds it. No data is read
#   here. A broken set-up stops the run now, with a readable message, not mid-training.
#
# Takes in
#   - WORKDIR (made by step 01 Project Setup): the project folder
#   - TABFLUX_CONFIG, an environment variable: the config file to read (relative
#     paths count from the project folder; unset = config.yaml there).
#     scripts/run_multi_tax_levels.R points it at a one-level copy per level,
#     named after the config it was made from and the level
#     (<config name>_<level>.yaml, in a folder of its own inside R's temporary
#     folder).
#   - TabPFN runs only: the config's runtime.tabpfn block (fallbacks: TABPFN_PYTHON,
#     TABPFN_ENV_NAME, TABPFN_CONDA_ROOT, TABPFN_MODEL_VERSION) and a Hugging Face
#     token (HF_TOKEN, else runtime.tabpfn.hf_token), required for v2.x weights only
#   - files: the config file; R/tabflux_config_helpers.R and nine more helper files
#     in R/; TabPFN runs only: ~/.Renviron and the project's .Renviron, whose
#     variables are all loaded while looking for the token
#
# What it does
#   1. Sets the CRAN server for installs, sources the config helpers and reads the
#      config into tabflux_config (defaults filled in, outdated keys translated).
#   2. Keeps the learners named in methods.pick as `methods` and prints them. Stops
#      on an unknown name, on mlp together with tabpfn (their torch libraries clash
#      in one R session) and on mlp without libtorch.
#   3. TabPFN only: chooses the Python (config first, then the TABPFN_* variables,
#      then defaults) and, before anything starts Python, sets the variables that
#      steer it: RETICULATE_PYTHON and PATH, TABPFN_MODEL_VERSION (default v3.5),
#      usage statistics off, a GPU-memory option, LD_LIBRARY_PATH for workers.
#   4. Installs missing packages and attaches them (mlr3fairness only when
#      dataset.pta is set; reticulate, the R package that runs Python, only for
#      TabPFN; mlr3torch only for mlp), then says which package wins for shared
#      function names (cor: stats; select, filter, rename, mutate, first: dplyr;
#      var: compositions).
#   5. TabPFN only: finds the Hugging Face token (stops without one for v2.x weights),
#      binds reticulate to that Python, checks the binding and that ssl, tabpfn,
#      torch and sklearn import; prints the versions of Python, numpy, the
#      tabpfn package and the TabPFN model (no paths).
#   6. Sources the nine other helper files in R/ (training, scoring, data,
#      selection, evaluation, prediction, cFMD, figures, summary).
#   7. With dataset.pta set, puts mlr3fairness on mlr3's list of packages for
#      its parallel workers (add_mlr3_worker_package()), so that they know the
#      column role "pta" that mlr3fairness adds (mlr3 sorts the columns of a
#      task into roles such as feature, target and group).
#
# Produces
#   - tabflux_config -> steps 03 Set Parameters and 04 Report title only;
#     is_absolute_path() -> step 03 (relative paths in the config)
#   - methods (short name -> label, e.g. ranger = "Random Forest") -> steps 13 Train
#     models, 14 Benchmark, 15 Prediction and 19 Feature Importance
#   - the helper functions and attached packages -> every later step
#   - with dataset.pta set: mlr3fairness on mlr3's list of packages for its
#     parallel workers -> the parallel tuning of steps 13 and 14
#   - TabPFN runs: the bound Python and the variables above -> every TabPFN fit and
#     prediction (steps 13-15, 18, 19; worker processes inherit the variables);
#     TABPFN_MODEL_VERSION also fixes TabPFN's tuning settings (tabpfn_search_params()).
#     A token found is exported as HF_TOKEN (and two older names) for Python's
#     weight download, and every variable of the two .Renviron files stays set for
#     the rest of the run (e.g. a GITHUB_TOKEN there reaches step 03's cFMD download).
#   - files: none (step 03 creates the run folder); may install missing packages
#   - in the report: notes on outdated config keys (if any); "Config source:
#     <file name>" (in wrapper runs the name of the one-level copy, see Takes
#     in); "Methods selected:" and the list; for TabPFN also "Using TabPFN env:
#     <name>" and the versions of Python, numpy, the tabpfn package and the
#     TabPFN model; no full path of a file or folder
#
# Random numbers
#   None in this code. In TabPFN runs, reticulate's use_python() draws from R's
#   random-number generator; harmless, because set.seed(seed) at the start of
#   step 03 resets the generator before anything that matters draws.
#
# To run it by hand: run step 01 first in the same R session; set TABFLUX_CONFIG
# beforehand to read another config than config.yaml. For TabPFN use a fresh R
# session: Python can be bound only once per session, and the step stops if a
# different Python was started earlier. Normally scripts/tabflux_run_level.R runs
# all 19 steps (see docs/getting-started/interactive.md).
# =============================================================================

# ---- Step code (moved from the notebook chunk "sourcing pkgs") ----
# The config loader below needs the yaml package. Tell R which server to
# download packages from first, so install.packages() also works when Quarto
# renders without a console to ask.
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("yaml", quietly = TRUE)) install.packages("yaml")

# Config helpers: load_tabflux_config() reads config.yaml and fills in defaults;
# tabflux_first_non_empty() and tabflux_resolve_hf_token() are used further down.
# TABFLUX_CONFIG is how scripts/run_multi_tax_levels.R hands each child render
# its own copy of config.yaml with tax_level cut down to a single rank; an
# interactive run reads the config.yaml at the project root instead.
source(file.path(WORKDIR, "R", "tabflux_config_helpers.R"))
config_path <- Sys.getenv("TABFLUX_CONFIG", unset = "config.yaml")
# Resolve a relative config path against the project root. knitr restores the
# working directory to analysis/ between chunks, so a bare "config.yaml" would
# resolve to analysis/config.yaml and the loader would stop. Same guard as for
# the input paths further down.
# An absolute path starts with "/" (Linux/macOS) or a drive letter (Windows).
is_absolute_path <- function(path) grepl("^(/|[A-Za-z]:)", path)
if (!is_absolute_path(config_path)) config_path <- file.path(WORKDIR, config_path)
tabflux_config <- load_tabflux_config(config_path)
# Name the config in the report by its file name only. The full path would
# show where the project sits on this machine, which a reader of the report
# does not need, and in a wrapper run it is a temporary file deleted after
# the run. There the file is the one-level copy the wrapper writes for each
# taxonomic level, named after the config it was made from and the level,
# e.g. config_metaflux_demo_genus.yaml (scripts/run_multi_tax_levels.R).
report_note("Config source: ", basename(config_path))

# ── Method selection ───────────────────────────────────────────────────────────
# Every classifier this notebook can tune. Names are mlr3's own learner ids
# ("classif.ranger", "classif.tabpfn", ...); values are the labels used in
# plots and tables. config methods.pick lists the subset to run; the shipped
# configs pick tabpfn and ranger (random forest), and the full cFMD category
# config adds xgboost.
#
# TabPFN needs the setup that follows: it exists only as a Python package, so R
# must be pointed at a Conda environment holding it, and it downloads its model
# weights on first use (v2.x with a Hugging Face token, HF_TOKEN; 3.x after a
# one-time licence acceptance on a Prior Labs account, which a non-interactive
# run confirms with the account's API key in TABPFN_TOKEN).
# Every other classifier here is a one-line R package load.
all_methods <- list(
  glmnet = "GLM elastic net",
  kknn = "K-Nearest Neighbor",
  mlp = "Multi-layer Perceptron",
  ranger = "Random Forest",
  svm = "Support Vector Machine",
  tabpfn = "TabPFN",
  xgboost = "XGBoost"
)

pick_method <- tabflux_config$methods$pick

# Keep only the picked methods; an unknown name is a config typo, stop now.
# `methods` (named list) drives the train / benchmark / prediction chunks.
# methods.pick lists learners explicitly; mlp and tabpfn cannot share one R
# session (check below).
miss <- setdiff(pick_method, names(all_methods))
if (length(miss)) stop(sprintf("Unknown methods: %s.", paste(miss, collapse = ", ")))
methods <- all_methods[pick_method]

# Two methods need extra runtimes: mlp needs R torch (mlr3torch); TabPFN needs
# Python through reticulate (the R package that starts a Python interpreter and
# talks to it from R). Both bring their own torch/CUDA libraries and cannot
# coexist in one R session, hence the check below.
needs_mlr3torch <- "mlp" %in% names(methods)
needs_tabpfn <- "tabpfn" %in% names(methods)

if (needs_mlr3torch && needs_tabpfn) {
  stop("Conflict: 'mlp' (mlr3torch) and 'tabpfn' (reticulate/Conda) cannot run in the same R session. ",
       "Remove one from 'pick_method' and rerun.")
}

# mlr3torch needs the libtorch backend, which the torch R package downloads
# separately from itself. Without it the learner builds and then throws
# "Lantern is not loaded" the first time it trains - after the download,
# preprocessing and feature selection have already run. Check it here instead.
# No GPU check: the MLP always trains on CPU (build_classification_learners()
# in R/tabflux_training_helpers.R sets device = "cpu").
if (needs_mlr3torch && !torch::torch_is_installed()) {
  stop("'mlp' needs the libtorch backend, which is not installed. ",
       "Install it with CUDA=cpu Rscript -e 'torch::install_torch()', ",
       "or drop 'mlp' from methods.pick.")
}

cat("Methods selected:\n"); print(methods)

# Locate the Conda installation root so we can find the TabPFN environment later.
# This must run before reticulate loads: otherwise reticulate attaches itself to
# whichever Python installation it finds first (e.g. a project-local ./venv) and
# the TabPFN environment stays unreachable for the rest of the session.
detect_conda_root <- function() {
  conda_bin <- ""
  # Try reticulate's API first; fall back to env var / PATH lookup.
  if (requireNamespace("reticulate", quietly = TRUE)) {
    conda_bin <- tryCatch(reticulate::conda_binary(), error = function(e) "")
  }
  if (!nzchar(conda_bin)) {
    conda_bin <- Sys.getenv("CONDA_EXE", unset = Sys.which("conda"))
  }
  if (!nzchar(conda_bin)) {
    return("")  # Conda not found; TabPFN will fail later with a clear message.
  }
  dirname(dirname(conda_bin))  # conda root = two levels above the conda binary
}

# Resolve the paths needed to launch the TabPFN Conda environment.
# Priority per field: config.yaml (runtime.tabpfn) > environment
# variable > default. The config wins because it is this project's own
# statement of what it runs with; the TABPFN_* variables in ~/.Renviron are the
# machine-wide fallback shared with other projects. To point THIS project
# elsewhere, edit config.yaml (or blank the field there).
# Returns: env_name, conda_root, env_prefix (full env path), python.
resolve_tabpfn_runtime <- function() {
  tabpfn_cfg <- tabflux_config$runtime$tabpfn
  # Conda root directory (parent of the envs/ folder)
  conda_root <- tabflux_first_non_empty(
    tabpfn_cfg$conda_root, Sys.getenv("TABPFN_CONDA_ROOT"), detect_conda_root()
  )
  # Name (or full path) of the Conda environment containing TabPFN + PyTorch.
  # The fallback is the TabPFN-3.5 environment, matching the v3.5 fallback for
  # the model version below.
  env_name <- tabflux_first_non_empty(
    tabpfn_cfg$env_name, Sys.getenv("TABPFN_ENV_NAME"), default = "tabflux-tabpfn35-gpu"
  )
  # Full path to the environment folder. If env_name is already an existing
  # directory it is used as it stands; anything else is treated as a bare
  # environment name and glued under <conda_root>/envs/. Watch out: a full path
  # that does not exist yet also lands in the second branch, so the "Python not
  # found" guard below then reports that glued-together path.
  env_prefix <- if (dir.exists(env_name)) {
    normalizePath(env_name, winslash = "/", mustWork = TRUE)
  } else {
    file.path(conda_root, "envs", env_name)
  }
  # Path to the Python binary inside the environment (config > env var > env_prefix)
  python <- tabflux_first_non_empty(
    tabpfn_cfg$python, Sys.getenv("TABPFN_PYTHON"), file.path(env_prefix, "bin", "python")
  )

  list(
    env_name = env_name,
    conda_root = conda_root,
    env_prefix = env_prefix,
    python = python
  )
}

# First TabPFN step: point every Python-related environment variable at the
# Conda env BEFORE any package is loaded. Packages attached below (reticulate,
# mlr3extralearners) may initialise Python on load, and reticulate reads these
# variables only at that moment. The second step (binding + checks) follows
# after the packages are attached.
if (needs_tabpfn) {
  tabpfn_runtime <- resolve_tabpfn_runtime()
  TABPFN_MODEL_VERSION <- tabflux_first_non_empty(
    tabflux_config$runtime$tabpfn$model_version, Sys.getenv("TABPFN_MODEL_VERSION"), default = "v3.5"
  )
  # Set these *before* reticulate starts up, so every later Python import lands
  # in the same TabPFN interpreter — including imports inside the background R
  # processes used for parallel work.
  # PYTORCH_ALLOC_CONF lets PyTorch reuse GPU memory more flexibly, so a long
  # run does not run out while memory is still free; the other three switch off
  # the usage statistics Hugging Face and TabPFN send to their developers.
  Sys.setenv(
    PYTORCH_ALLOC_CONF = "expandable_segments:True",
    TABPFN_DISABLE_TELEMETRY = "1",
    HF_HUB_DISABLE_TELEMETRY = "1",
    DO_NOT_TRACK = "1",
    TABPFN_MODEL_VERSION = TABPFN_MODEL_VERSION,
    RETICULATE_MINICONDA_PATH = tabpfn_runtime$conda_root,
    RETICULATE_PYTHON = tabpfn_runtime$python,
    PATH = paste(dirname(tabpfn_runtime$python), Sys.getenv("PATH"), sep = .Platform$path.sep)
  )
  # Prepend the env's lib/ directory to LD_LIBRARY_PATH so PyTorch's shared
  # libraries (libcuda, etc.) are found at runtime on Linux. A running process
  # cannot change its own loader path, so this reaches only the worker processes
  # started later. For the render itself scripts/run_multi_tax_levels.R sets
  # LD_LIBRARY_PATH before starting quarto; a direct `quarto render` needs it
  # exported in the shell (see docs/troubleshooting.md).
  tabpfn_lib_dir <- file.path(tabpfn_runtime$env_prefix, "lib")
  if (dir.exists(tabpfn_lib_dir)) {
    ld_parts <- c(tabpfn_lib_dir, Sys.getenv("LD_LIBRARY_PATH", unset = ""))
    Sys.setenv(LD_LIBRARY_PATH = paste(ld_parts[nzchar(ld_parts)], collapse = .Platform$path.sep))
  }
  # The environment's name only: env_name may be the environment's full path
  # (runtime.tabpfn.env_name), which says where Conda sits on this machine.
  # basename() keeps the last part, the environment's name, and leaves a
  # bare name such as "tabflux-tabpfn35-gpu" as it is.
  report_note("Using TabPFN env: ", basename(tabpfn_runtime$env_name))
}

# ── Package loading ────────────────────────────────────────────────────────────
# is_installed(): TRUE if the package is in the library. Works before pacman
# is available, which is why it is not pacman::p_isinstalled().
is_installed <- function(pkg) pkg %in% rownames(installed.packages())

# mlr3extralearners is not on CRAN: it holds the community learners, including
# the TabPFN wrapper (classif.tabpfn). Installed once from GitHub via remotes.
if (!is_installed("remotes")) install.packages("remotes")
if (!is_installed("mlr3extralearners")) remotes::install_github("mlr-org/mlr3extralearners@*release")

if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")

# Load conflicted first and settle the 'cor' clash before anything else
# attaches: without this, loading zCompositions (whose dependencies call cor()
# on attach) errors under conflicted, and pacman then re-downloads the package
# on every single render believing it is broken.
pacman::p_load("conflicted")
conflict_prefer("cor", "stats", quiet = TRUE)

# Everything the notebook needs, grouped by role:
#   mlr3*, paradox            – tasks, tuning, filters, wrapper feature selection
#   mlr3learners, ranger, kknn – the classic learners and their mlr3 wrappers
#   compositions, zCompositions – zero replacement + CLR for the ordination plots
#   Rtsne – t-SNE; factoextra – the PCA plots (the PCA itself is base R prcomp())
#   smotefamily – SMOTE; iml – SHAP values; stabm, fastVoteR – selection stability
#   future, future.apply, callr, progressr – parallel workers and progress bars
#   parallelly – how many cores this R process may use (step 03, num_threads
#                "auto"); future depends on it, so it comes with future anyway
#   tidyverse, data.table, magrittr – data handling; patchwork – multi-panel figures
base_pkgs <- c(
  "callr","compositions","data.table","emoa",
  "factoextra","fastVoteR","FSelectorRcpp","future",
  "future.apply","jsonlite","kknn","iml","magrittr","mlr3filters","mlr3fselect","mlr3hyperband",
  "mlr3learners","mlr3pipelines","mlr3tuning",
  "mlr3viz","paradox","parallel","parallelly","patchwork",
  "progressr","ranger","scales","smotefamily","stabm","tidyverse","Rtsne",
  "zCompositions"
)

# mlr3fairness is loaded ONLY when a protected attribute is configured. It is
# not a passive dependency: on load it registers an extra 'pta' column role on
# every mlr3 task. Parallel tuning workers that have not loaded it then reject
# those tasks ("extra elements {'pta'}"), so keeping it out of sessions that
# don't use fairness metrics avoids the mismatch there. When it is loaded, the
# end of this step has the workers load it too (add_mlr3_worker_package()).
pta_setting <- tabflux_config$dataset$pta
pta_configured <- length(pta_setting) > 0 && nzchar(trimws(as.character(pta_setting[[1]])))
if (pta_configured) base_pkgs <- c(base_pkgs, "mlr3fairness")

# Installed but deliberately not attached with library(); called as
# package::function() instead:
#   R.utils – lets data.table::fread() read .csv.gz input directly. Attaching
#             it would mask many base R functions of the same name.
#   digest  – md5 hashes for the sequence-based feature IDs
#             (tabflux_data_helpers.R).
for (ns_pkg in c("R.utils", "digest")) {
  if (!requireNamespace(ns_pkg, quietly = TRUE)) install.packages(ns_pkg)
}

# Method-dependent extras. mlr3extralearners is attached either way (of the
# methods above only tabpfn lives there); reticulate only when TabPFN
# must talk to Python; mlr3torch only for the MLP.
torch_pkgs   <- if (needs_mlr3torch) c("mlr3torch") else character()
tabpfn_pkgs  <- if (needs_tabpfn) c("reticulate","mlr3extralearners") else "mlr3extralearners"

# Attach everything in one go; p_load installs from CRAN whatever is missing.
pkgs <- unique(c(base_pkgs, torch_pkgs, tabpfn_pkgs))
do.call(pacman::p_load, c(as.list(pkgs), install = TRUE))

# Several attached packages define functions with the same name; state once
# which one wins when the name is used unqualified. dplyr's verbs clash with
# stats (filter) and data.table (first); compositions::var beats stats::var.
conflict_prefer("select", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("rename", "dplyr")
conflict_prefer("mutate", "dplyr")
conflict_prefer("first", "dplyr")
conflict_prefer("var", "compositions")

# ── TabPFN: bind R to the Conda Python and verify it ──────────────────────────
# Second TabPFN step, after the packages are attached. Nothing here touches the
# data: it checks that the Python side is the one we configured and stops with a
# readable message if not. TabPFN downloads its pretrained weights on first use:
# v2.x weights need a Hugging Face token (HF_TOKEN), 3.x weights need a
# one-time licence acceptance on a Prior Labs account (a non-interactive run
# confirms it with the account's API key in TABPFN_TOKEN).
if (needs_tabpfn) {
  # Hugging Face access token, required per TabPFN generation, not always:
  #   v2.x  – the weights come from Hugging Face with an access token
  #           (HF_TOKEN). Without one the notebook stops here with a readable
  #           message, before any data work.
  #   v3.x  – the repository is public. The download is gated instead on a
  #           one-time licence acceptance on a Prior Labs account (made in the
  #           browser; a non-interactive run confirms it with the account's
  #           API key in TABPFN_TOKEN). tabpfn checks this only when it must
  #           download, so a cached checkpoint needs neither. Demanding a HF
  #           token would block runs that can proceed.
  tabpfn_version_key <- tolower(TABPFN_MODEL_VERSION)
  hf_token_required <- !grepl("^v?3", tabpfn_version_key)
  token <- tabflux_resolve_hf_token(
    tabpfn_cfg = tabflux_config$runtime$tabpfn,
    project_dir = WORKDIR
  )
  if (hf_token_required && !nzchar(token)) {
    stop(
      paste(
        "HF_TOKEN missing.",
        paste0("TabPFN v2.x weights (model_version ", TABPFN_MODEL_VERSION, ") need a Hugging Face access token."),
        "Define the token in ~/.Renviron, the project .Renviron, the system environment,",
        "or runtime.tabpfn.hf_token in config.yaml before running TabPFN.",
        "TabPFN 3.x (model_version v3.5) needs no Hugging Face token."
      )
    )
  }
  if (!hf_token_required && !nzchar(token)) {
    message("TabPFN ", TABPFN_MODEL_VERSION,
            ": no Hugging Face token needed. The weights download after a one-time ",
            "licence acceptance on a Prior Labs account (a non-interactive run needs ",
            "the account's API key in TABPFN_TOKEN), or come from ",
            "the model cache if they are already there.")
  }
  
  # Configure Conda / reticulate environment: resolve paths and export to global vars
  # for easy inspection in later chunks.
  tabpfn_runtime <- resolve_tabpfn_runtime()
  TABPFN_ENV_NAME   <- tabpfn_runtime$env_name    # Conda env name (e.g. "tabflux-tabpfn35-gpu")
  TABPFN_CONDA_ROOT <- tabpfn_runtime$conda_root  # Conda installation root
  TABPFN_ENV_PREFIX <- tabpfn_runtime$env_prefix  # Full path to the env directory
  TABPFN_PYTHON     <- tabpfn_runtime$python       # Python binary path inside the env

  # Guard 1: The Python binary must physically exist before reticulate tries to load it.
  if (!file.exists(TABPFN_PYTHON)) {
    stop(sprintf(
      "TabPFN Python not found at '%s'. Set TABPFN_PYTHON or TABPFN_CONDA_ROOT/TABPFN_ENV_NAME correctly.",
      TABPFN_PYTHON
    ))
  }

  # Guard 2: If reticulate already loaded a different Python (e.g. from a previous
  # chunk or a stale session), any use_python() call below will be silently ignored
  # and we would end up with the wrong interpreter. Catch this before it causes
  # cryptic import errors later.
  if (reticulate::py_available(initialize = FALSE)) {
    current_cfg <- reticulate::py_config()
    current_python <- normalizePath(current_cfg$python, winslash = "/", mustWork = FALSE)
    requested_python <- normalizePath(TABPFN_PYTHON, winslash = "/", mustWork = FALSE)
    if (!identical(current_python, requested_python)) {
      stop(sprintf(
        paste(
          "reticulate is already initialized to '%s' instead of '%s'.",
          "Restart R and run the steps again from step 01."
        ),
        current_python,
        requested_python
      ))
    }
  }

  # Bind reticulate to the TabPFN Python and then verify the binding took effect.
  use_python(TABPFN_PYTHON, required = TRUE)
  py_cfg <- reticulate::py_config()
  bound_python    <- normalizePath(py_cfg$python,   winslash = "/", mustWork = FALSE)
  requested_python <- normalizePath(TABPFN_PYTHON, winslash = "/", mustWork = FALSE)
  if (!identical(bound_python, requested_python)) {
    stop(sprintf(
      paste(
        "reticulate bound to '%s' instead of '%s'.",
        "Restart R and run the steps again from step 01."
      ),
      bound_python,
      requested_python
    ))
  }

  # Guard 3: Verify that the four Python packages mlr3's TabPFN learner depends on
  # can be imported. Fail here with a clear message rather than letting
  # the first predict() call crash inside the tuning loop.
  import_error <- tryCatch({
    reticulate::py_run_string("import ssl, tabpfn, torch, sklearn")
    NULL
  }, error = function(e) {
    e
  })
  if (inherits(import_error, "error")) {
    stop(sprintf(
      "Python '%s' failed the TabPFN import check: %s",
      bound_python,
      conditionMessage(import_error)
    ))
  }

  # Record the Python side in the report: the versions of Python, numpy and
  # the tabpfn package, and the TabPFN model version it will load. Versions
  # only: up to TabFlux 1.6.0 this printed reticulate's py_config() listing
  # (py_cfg, read above), whose paths of the interpreter, libpython and numpy
  # say where Python sits on this machine, not what the analysis ran with.
  # Python prints the four lines itself; reticulate passes Python's printed
  # output on to R's, so they reach the report like any printed line. The
  # checks above (the binding, the imports) are unchanged.
  reticulate::py_run_string("
import platform
import numpy
import tabpfn
from tabpfn.settings import settings
print('Python:', platform.python_version())
print('numpy:', numpy.__version__)
print('tabpfn package:', tabpfn.__version__)
print('model version:', settings.tabpfn.model_version)
")
}

# Load the project's own helper functions (plain R files under R/).
# tabflux_training_helpers.R: build_classification_learners(), train_methods(), ...
#                            → used by the "Train models" and "Benchmark" chunks
# tabflux_scoring_helpers.R:  collect_benchmark_scores(), score_prediction_metrics()
#                            → used from "Benchmark" through "External Test Set"
# tabflux_data_helpers.R:     taxon_assignments_at_rank(), aggregate_counts_by_taxon(),
#                            sequence_based_feature_ids(), normalize_abundance(),
#                            align_features_to_reference() → used by the import,
#                            normalize, and external-test chunks.
source(file.path(WORKDIR, "R", "tabflux_training_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_scoring_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_data_helpers.R"))
# tabflux_selection_helpers.R:  select_features() — wrapper feature selection,
#                              run for the final model and inside outer folds
# tabflux_evaluation_helpers.R: build_outer_resampling(), run_outer_evaluation()
#                              — the outer evaluation loop (nested resampling)
source(file.path(WORKDIR, "R", "tabflux_selection_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_evaluation_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_prediction_helpers.R"))   # prediction-set summaries, bootstrap intervals, dumbbells
source(file.path(WORKDIR, "R", "tabflux_cfmd_helpers.R"))
# tabflux_figure_helpers.R: show_and_save_figure() (PNG + SVG copies of the
#                           report figures), and shap_class_summary() +
#                           plot_shap_by_class() for the per-class SHAP figure
#                           in the Feature Importance chunk.
source(file.path(WORKDIR, "R", "tabflux_figure_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_summary_helpers.R"))    # lodo_chance_level(), shorten_heldout_label() — the per-group figure below draws chance and its axis labels exactly as the multi-level wrapper does

# With a protected attribute (dataset.pta), mlr3fairness is attached above and
# every task carries its column role "pta". Tuning with more than one worker
# (execution.num_jobs above 1, or auto, the default) runs in worker processes.
# Before a fit, a worker loads the packages the learner names and those on
# mlr3's own list; mlr3fairness is on neither, because it does not put itself
# on mlr3's list. Put it there, or the workers reject the task at every
# preprocessing step that rewrites column roles, which nearly every learner
# graph has, and every parallel tuning fit of such a graph fails
# (add_mlr3_worker_package(), R/tabflux_training_helpers.R).
if (pta_configured) add_mlr3_worker_package("mlr3fairness")
# ---- End of step code ----
