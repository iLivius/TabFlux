# =============================================================================
# Step 02 of 19: Methods and Libraries
# =============================================================================
# Why this step
#   Sets up the R session for modelling: the config, the learners it picks
#   (mlr3's word for a model type), the R packages, TabFlux's helper functions
#   and, for TabPFN (a pre-trained model that exists only in Python), the link
#   from R to its Python. No data is read yet, so a broken set-up (a typo in
#   methods.pick, mlp without libtorch, a missing TabPFN Python, Python module
#   or v2.x token) stops the run early. Comes after step 01 (project folder),
#   before step 03 (run settings).
#
# Takes in
#   - step 01: WORKDIR
#   - files: the config named by TABFLUX_CONFIG (unset: config.yaml); for
#     TabPFN also ~/.Renviron and the project's .Renviron (Hugging Face token)
# What it does
#   1. Reads the config into tabflux_config (defaults filled in).
#   2. Keeps the picked learners as `methods`; stops on an unknown name, on mlp
#      together with tabpfn, and on mlp without libtorch (torch's backend).
#   3. TabPFN only: chooses its Python, sets the variables that steer it.
#   4. Installs missing R packages, attaches them, settles name clashes.
#   5. TabPFN only: checks for the Hugging Face token, binds R to that Python,
#      checks that TabPFN's modules import.
#   6. Sources nine helper files in R/ (all but the config and runner helpers).
#   7. With dataset.pta set, has mlr3's parallel workers (extra R processes that
#      run the tuning fits of steps 13 and 14 side by side) load mlr3fairness.
# Produces
#   - tabflux_config -> steps 03 and 04; is_absolute_path() -> step 03
#   - methods (short name -> label, e.g. ranger = "Random Forest") -> steps 03,
#     13 to 15, 18 and 19
#   - the attached packages and helper functions -> every later step
#   - TabPFN runs: the bound Python and its environment variables -> every
#     TabPFN fit and prediction (steps 13 to 15, 18, 19)
#   - files: none (step 03 creates the run folder); may install R packages
#   - In the report: notes on outdated config keys, the config file name, the
#     methods; TabPFN runs: the environment name and the Python-side versions.
# Random numbers
#   None in this code. In TabPFN runs reticulate's use_python() draws from R's
#   generator; harmless, because set.seed(seed) at the start of step 03 resets
#   it before anything that matters draws.
# Run by hand: run step 01 first in the same R session
#   (docs/getting-started/interactive.md); normally the step runner runs all 19.
# Former notebook chunk: "sourcing pkgs" (TabFlux 1.6.0 and earlier).
# =============================================================================

# ---- Step code ----
# Where install.packages() downloads from, set before the first install: in a
# non-interactive run (the step runner) R cannot ask for a server, and the
# install would fail. This replaces the repository R started with (in the
# container image a dated snapshot, where every package is already installed).
# The config loader below needs yaml.
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("yaml", quietly = TRUE)) install.packages("yaml")

# WORKDIR is the project folder, set by step 01; TabFlux's helper files sit in
# its R/ folder.
# Config helpers (R/tabflux_config_helpers.R): load_tabflux_config() reads the
# config, fills in defaults and translates outdated keys with a note;
# report_note() writes a note for the report; tabflux_first_non_empty() and
# tabflux_resolve_hf_token() serve the TabPFN set-up further down.
# TABFLUX_CONFIG, an environment variable, names the config file. The wrapper
# sets it, for each taxonomic level, to a copy of the config cut down to that
# level; unset, the project's config.yaml is read. By hand, set it before this
# step to read another config.
source(file.path(WORKDIR, "R", "tabflux_config_helpers.R"))
config_path <- Sys.getenv("TABFLUX_CONFIG", unset = "config.yaml")
# A relative config path counts from the project folder, not from R's working
# folder: the step runner runs every step inside analysis/ (run_step(),
# R/tabflux_runner_helpers.R), where a bare "config.yaml" would not be found.
# is_absolute_path(): TRUE for a path that starts with "/" (Linux/macOS) or a
# drive letter (Windows). Input: a path from TABFLUX_CONFIG or the config.
# Used here and by step 03 (input files, cFMD cache folder, output.dir).
is_absolute_path <- function(path) grepl("^(/|[A-Za-z]:)", path)
if (!is_absolute_path(config_path)) config_path <- file.path(WORKDIR, config_path)
tabflux_config <- load_tabflux_config(config_path)
# Name the config in the report by its file name only: the full path would show
# where the project sits on this machine. In a wrapper run this is the
# one-level copy, named after the original config and the level (e.g.
# config_metaflux_demo_genus.yaml) and kept in a temporary folder that is
# deleted when the wrapper ends (scripts/run_multi_tax_levels.R).
report_note("Config source: ", basename(config_path))

# ── Method selection ───────────────────────────────────────────────────────────
# Every learner TabFlux can tune. Name: the short name used in methods.pick
# (mlr3's learner id without "classif.", e.g. ranger = classif.ranger); value:
# its label in the method list below, the training log and step 19's figures.
# The tables and figures of steps 14 to 18 take their labels from
# recode_method_labels() (R/tabflux_scoring_helpers.R): change both together.
# The shipped configs pick tabpfn and ranger (random forest);
# config_cfmd_category.yaml adds xgboost. All but TabPFN are R packages;
# TabPFN needs the Python set-up further down.
all_methods <- list(
  glmnet = "GLM elastic net",
  kknn = "K-Nearest Neighbor",
  mlp = "Multi-layer Perceptron",
  ranger = "Random Forest",
  svm = "Support Vector Machine",
  tabpfn = "TabPFN",
  xgboost = "XGBoost"
)

# methods.pick as a plain character vector (load_tabflux_config() turns any
# YAML form of the list into one).
pick_method <- tabflux_config$methods$pick

# Keep only the picked learners. An unknown name is a typo in the config: stop
# now, before any data work. `methods` (short name -> label) is what later
# steps read (steps 03, 13 to 15, 18 and 19).
miss <- setdiff(pick_method, names(all_methods))
if (length(miss)) stop(sprintf("Unknown methods: %s.", paste(miss, collapse = ", ")))
methods <- all_methods[pick_method]

# Two learners bring their own torch/CUDA libraries: mlp through R's torch
# package (mlr3torch), TabPFN through Python (reticulate, the R package that
# starts a Python interpreter and talks to it from R). The two sets cannot
# coexist in one R session: stop if both are picked (run them from two
# separate configs).
needs_mlr3torch <- "mlp" %in% names(methods)
needs_tabpfn <- "tabpfn" %in% names(methods)

if (needs_mlr3torch && needs_tabpfn) {
  stop("Conflict: 'mlp' (mlr3torch) and 'tabpfn' (reticulate/Conda) cannot run in the same R session. ",
       "Remove one from 'pick_method' and rerun.")
}

# mlp also needs libtorch, the compiled backend the torch R package downloads
# separately. Without it the learner is built but fails at its first fit
# ("Lantern is not loaded"), after import, preprocessing and feature selection
# have run: check it here instead. No GPU check: the MLP always trains on the
# CPU (device = "cpu" in build_classification_learners(),
# R/tabflux_training_helpers.R).
if (needs_mlr3torch && !torch::torch_is_installed()) {
  stop("'mlp' needs the libtorch backend, which is not installed. ",
       "Install it with CUDA=cpu Rscript -e 'torch::install_torch()', ",
       "or drop 'mlp' from methods.pick.")
}

# The picked learners, listed in the report.
cat("Methods selected:\n"); print(methods)

# Find the Conda installation folder (the one holding envs/), used to build the
# TabPFN environment's path when neither the config nor TABPFN_CONDA_ROOT
# gives it. Asks reticulate for the conda program, else the CONDA_EXE
# variable, else `conda` on the PATH. Returns the folder two levels above the
# program (<root>/bin/conda), or "" without Conda: fine when the Python or the
# environment's full path is given (the container image gives the Python),
# else the Python check further down stops. Called by resolve_tabpfn_runtime().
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
    return("")  # no Conda found (see above)
  }
  dirname(dirname(conda_bin))  # conda root = two levels above the conda binary
}

# Work out where TabPFN's Python is. Each answer comes from the config's
# runtime.tabpfn block first, then from its environment variable
# (TABPFN_CONDA_ROOT, TABPFN_ENV_NAME, TABPFN_PYTHON), then from a default or
# a guess. The config wins: it is the project's own record of what it runs
# with, while the variables (e.g. in ~/.Renviron) are a machine-wide fallback.
# load_tabflux_config() gives env_name a default, so TABPFN_ENV_NAME counts
# only when the config sets env_name to "".
# Input: tabflux_config (above). Returns a list: env_name, conda_root,
# env_prefix (the environment's folder) and python (its Python program).
# Called by both TabPFN parts below.
resolve_tabpfn_runtime <- function() {
  tabpfn_cfg <- tabflux_config$runtime$tabpfn
  # Conda root directory (parent of the envs/ folder)
  conda_root <- tabflux_first_non_empty(
    tabpfn_cfg$conda_root, Sys.getenv("TABPFN_CONDA_ROOT"), detect_conda_root()
  )
  # Name (or full path) of the Conda environment holding TabPFN and PyTorch.
  # The default is the TabPFN-3.5 environment, to match the default model
  # version v3.5 below.
  env_name <- tabflux_first_non_empty(
    tabpfn_cfg$env_name, Sys.getenv("TABPFN_ENV_NAME"), default = "tabflux-tabpfn35-gpu"
  )
  # The environment's folder: env_name itself when it is an existing folder,
  # else <conda_root>/envs/<env_name>. A full path that does not exist yet
  # also takes the second branch, so the "Python not found" check below then
  # reports that glued-together path.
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

# TabPFN, part 1 of 2: point every Python-related environment variable at the
# TabPFN environment before any package is attached. reticulate reads them
# when Python starts, and Python can start only once per R session, so they
# must be right before anything could start it; for the same reason a TabPFN
# run by hand needs a fresh R session. Part 2 (token, binding, checks) follows
# once the packages are attached.
if (needs_tabpfn) {
  tabpfn_runtime <- resolve_tabpfn_runtime()
  # TabPFN generation (which weights to load): the config, else the
  # TABPFN_MODEL_VERSION variable, else v3.5. load_tabflux_config() fills in
  # v3.5 for a missing key, so the variable counts only when the config sets
  # model_version to "".
  TABPFN_MODEL_VERSION <- tabflux_first_non_empty(
    tabflux_config$runtime$tabpfn$model_version, Sys.getenv("TABPFN_MODEL_VERSION"), default = "v3.5"
  )
  # TabPFN never runs in the parallel workers: mlr3 starts a new R process for
  # each TabPFN fit and prediction ("callr" mode, set in
  # prepare_method_learner(), R/tabflux_training_helpers.R) and, between calls,
  # keeps the fitted model in this R session's Python. The variables below are
  # exported, so that Python and every R process started later see them,
  # above all the R processes that run TabPFN:
  #   PYTORCH_ALLOC_CONF lets PyTorch reuse freed GPU memory more flexibly, so
  #     a long run does not run out while memory is still free;
  #   TABPFN_DISABLE_TELEMETRY, HF_HUB_DISABLE_TELEMETRY and DO_NOT_TRACK switch
  #     off the usage statistics TabPFN and Hugging Face send their developers;
  #   TABPFN_MODEL_VERSION: the weights Python's tabpfn loads; R's
  #     tabpfn_search_params() reads it too, to fix TabPFN's settings for that
  #     generation (n_estimators; softmax_temperature for v2.x);
  #   RETICULATE_MINICONDA_PATH and RETICULATE_PYTHON: the Conda installation
  #     and the Python reticulate uses; PATH: the environment's bin/ first.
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
  # Put the environment's lib/ folder first in LD_LIBRARY_PATH, the list of
  # folders where Linux looks for shared libraries (e.g. the MKL libraries of
  # the conda-forge PyTorch in the v2.5 environment). A running process cannot
  # change its own list, so this reaches only R processes started later, such
  # as the one that runs each TabPFN fit and prediction. For the R process that
  # runs the steps, the wrapper sets it before starting the step runner (Conda
  # environments only); a run by hand needs it exported in the shell first
  # (docs/troubleshooting.md).
  tabpfn_lib_dir <- file.path(tabpfn_runtime$env_prefix, "lib")
  if (dir.exists(tabpfn_lib_dir)) {
    ld_parts <- c(tabpfn_lib_dir, Sys.getenv("LD_LIBRARY_PATH", unset = ""))
    Sys.setenv(LD_LIBRARY_PATH = paste(ld_parts[nzchar(ld_parts)], collapse = .Platform$path.sep))
  }
  # Name the environment by its last path part: env_name may be a full path
  # (runtime.tabpfn.env_name), which would show where Conda sits on this
  # machine; a bare name such as "tabflux-tabpfn35-gpu" stays as it is.
  report_note("Using TabPFN env: ", basename(tabpfn_runtime$env_name))
}

# ── Package loading ────────────────────────────────────────────────────────────
# is_installed(): TRUE when the package `pkg` is installed. Base R on purpose:
# it runs before pacman is installed (so not pacman::p_isinstalled()). Used
# for remotes and mlr3extralearners just below.
is_installed <- function(pkg) pkg %in% rownames(installed.packages())

# mlr3extralearners holds mlr3's community learners, TabPFN's among them
# (classif.tabpfn). It is not on CRAN: when missing, it is installed from
# GitHub (latest release) with remotes. The container image ships it at a
# fixed commit.
if (!is_installed("remotes")) install.packages("remotes")
if (!is_installed("mlr3extralearners")) remotes::install_github("mlr-org/mlr3extralearners@*release")

# pacman, installed if missing: its p_load() attaches packages and installs
# the missing ones (below).
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")

# conflicted turns a function name that two attached packages share into an
# error, instead of silently using the package attached last. Load it first and
# settle the 'cor' clash before anything else is attached: NADA (attached with
# zCompositions) and compositions both define their own cor(), and every
# unqualified cor() call must mean stats::cor().
pacman::p_load("conflicted")
conflict_prefer("cor", "stats", quiet = TRUE)

# The packages every run attaches, by role:
#   mlr3*, paradox            – tasks, tuning, filters, feature selection;
#                               FSelectorRcpp – the information-gain filter;
#                               emoa – mlr3hyperband's tuners need it to rank
#                               settings on two scores at once (balanced
#                               accuracy and logloss)
#   mlr3learners, ranger, kknn – the classic learners and their mlr3 wrappers
#   compositions, zCompositions – zero replacement + CLR for the ordination
#                               plots (steps 07 and 12)
#   Rtsne – t-SNE; factoextra – the PCA plots (the PCA itself is base R prcomp())
#   smotefamily – SMOTE; iml – SHAP values and permutation importance
#                 (step 19); stabm, fastVoteR – stability and consensus ranking
#                 of the taxa that feature selection keeps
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

# mlr3fairness (fairness metrics for a protected attribute, dataset.pta) is
# attached only when dataset.pta names a column. Attaching it adds the column
# role "pta" to every mlr3 task (mlr3 sorts a task's columns into roles such as
# feature, target and group), and parallel workers that have not loaded it
# reject such tasks ("extra elements {'pta'}"). So runs without dataset.pta
# never load it; runs with it have the workers load it too (end of this step).
pta_setting <- tabflux_config$dataset$pta
pta_configured <- length(pta_setting) > 0 && nzchar(trimws(as.character(pta_setting[[1]])))
if (pta_configured) base_pkgs <- c(base_pkgs, "mlr3fairness")

# Installed but not attached; called as package::function() instead:
#   R.utils – lets data.table::fread() read .csv.gz input directly. Attached,
#             it would mask many base R functions of the same name.
#   digest  – md5 hashes for the sequence-based feature IDs
#             (sequence_based_feature_ids(), R/tabflux_data_helpers.R).
for (ns_pkg in c("R.utils", "digest")) {
  if (!requireNamespace(ns_pkg, quietly = TRUE)) install.packages(ns_pkg)
}

# Learner-specific packages: mlr3extralearners always (of the learners above
# only TabPFN lives there, but it is attached either way); reticulate only for
# TabPFN; mlr3torch only for mlp.
torch_pkgs   <- if (needs_mlr3torch) c("mlr3torch") else character()
tabpfn_pkgs  <- if (needs_tabpfn) c("reticulate","mlr3extralearners") else "mlr3extralearners"

# Attach everything in one go; p_load installs from CRAN whatever is missing.
pkgs <- unique(c(base_pkgs, torch_pkgs, tabpfn_pkgs))
do.call(pacman::p_load, c(as.list(pkgs), install = TRUE))

# Several attached packages define functions with the same name; state once
# which one wins when the name is used unqualified. dplyr's verbs clash with
# MASS (select; attached with zCompositions), stats (filter) and data.table
# (first); no attached package shares rename or mutate, so those two lines
# are a precaution. compositions::var beats stats::var.
conflict_prefer("select", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("rename", "dplyr")
conflict_prefer("mutate", "dplyr")
conflict_prefer("first", "dplyr")
conflict_prefer("var", "compositions")

# ── TabPFN: bind R to its Python and check it ──────────────────────────────────
# TabPFN, part 2 of 2, now that the packages are attached. Nothing here touches
# the data: it checks that the Python side is the one set up in part 1 and
# stops with a readable message if not.
if (needs_tabpfn) {
  # The Hugging Face access token, needed only for v2.x weights, which come
  # from Hugging Face: without a token, stop here, before any data work.
  # 3.x weights need no token: their download is unlocked by a one-time
  # licence acceptance on a Prior Labs account (in the browser; a
  # non-interactive run confirms it with the account's API key in
  # TABPFN_TOKEN), and only when they are not cached yet. Without a Hugging
  # Face token, a message says so.
  # tabflux_resolve_hf_token() reads ~/.Renviron and the project's .Renviron
  # (their variables stay set, e.g. a GITHUB_TOKEN for step 03's cFMD
  # download), takes HF_TOKEN or one of two older names, else
  # runtime.tabpfn.hf_token, and exports the token under all three names.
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
  
  # Resolve the paths again and keep them as global objects: the checks below
  # use them, and they are handy for a look by hand (no later step reads them).
  tabpfn_runtime <- resolve_tabpfn_runtime()
  TABPFN_ENV_NAME   <- tabpfn_runtime$env_name    # Conda env name (e.g. "tabflux-tabpfn35-gpu")
  TABPFN_CONDA_ROOT <- tabpfn_runtime$conda_root  # Conda installation root
  TABPFN_ENV_PREFIX <- tabpfn_runtime$env_prefix  # Full path to the env directory
  TABPFN_PYTHON     <- tabpfn_runtime$python       # Python binary path inside the env

  # Guard 1: the Python program must exist; the message shows the path tried.
  if (!file.exists(TABPFN_PYTHON)) {
    stop(sprintf(
      "TabPFN Python not found at '%s'. Set TABPFN_PYTHON or TABPFN_CONDA_ROOT/TABPFN_ENV_NAME correctly.",
      TABPFN_PYTHON
    ))
  }

  # Guard 2: Python can start only once per R session. If code run earlier in
  # this R session has already started another Python, the TabPFN one can no
  # longer be bound: stop and ask for a restart of R.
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

  # Bind reticulate to the TabPFN Python, start it (py_config()) and check that
  # the Python now running is the one requested.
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

  # Guard 3: the Python modules the TabPFN learner relies on must import: ssl
  # (TabPFN downloads its weights over HTTPS), tabpfn, torch and sklearn. Fail
  # here, with Python's error message, rather than at the first TabPFN fit
  # inside the tuning.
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
  # only: paths would show where Python sits on this machine. Python prints
  # the four lines itself; reticulate passes them on to R's output, so they
  # reach the report like any printed line.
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

# TabFlux's own helper functions, R/tabflux_<name>_helpers.R, and the steps
# that call them:
#   training   – learners, capped SMOTE/ADASYN, tuning, majority-class
#                stand-in -> steps 10, 13-15, 18, 19 (and the last line here)
#   scoring    – metric tables from predictions -> steps 14, 18
#   data       – feature IDs, counts per taxon, normalisation -> steps 05, 08, 18
#   selection  – wrapper feature selection (taxa picked by refitting a learner
#                on ever smaller taxon sets) -> step 11, step 14's outer folds
#   evaluation – test split, outer/inner folds, outer evaluation -> steps 09, 14
#   prediction – prediction-set summaries, bootstrap intervals, dumbbell
#                plots, SHAP set-up -> steps 14-16, 18, 19
#   cfmd       – cFMD download and input files -> step 03
#   figure     – report figure files, per-class SHAP figure -> steps 14, 15, 19
#   summary    – the per-group figure's chance line and labels, drawn as the
#                wrapper draws them -> step 14
source(file.path(WORKDIR, "R", "tabflux_training_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_scoring_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_data_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_selection_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_evaluation_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_prediction_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_cfmd_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_figure_helpers.R"))
source(file.path(WORKDIR, "R", "tabflux_summary_helpers.R"))

# With dataset.pta set, every task carries mlr3fairness's column role "pta".
# Tuning with more than one worker (execution.num_jobs above 1, or "auto", the
# default) fits in worker processes, which load only the packages the learner
# names and those on mlr3's own list; mlr3fairness does not put itself on that
# list. Without this line the workers reject the task at every preprocessing
# step that rewrites column roles (nearly every learner graph has one), and
# every parallel tuning fit of such a graph fails
# (add_mlr3_worker_package(), R/tabflux_training_helpers.R).
if (pta_configured) add_mlr3_worker_package("mlr3fairness")
# ---- End of step code ----
