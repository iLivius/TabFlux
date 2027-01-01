"""Pre-launch checks for tabflux: the machine, the databases and this workflow's own rules.

Usage: preflight.py --config PATH [--json] [--databases-only]
Exit 0: all pass. Exit 1: warnings. Exit 2: failures. It only reads; it never deletes or changes anything.
Standard library and PyYAML only. The shared checks live in preflight_lib.py next to this file.

What is checked where:
  - main() at the end, with preflight_lib.py: what every workflow needs (output folder, free space, memory, screen).
  - The functions for TabFlux in between: R and Quarto, the input tables, the run date, TabPFN's Python, weights and
    key, the GPU, and the cached cFMD profiles (food metagenomes that TabFlux downloads by itself).
  - Not here: the other settings and the R packages. "Rscript scripts/run_multi_tax_levels.R --check <config>" tests
    them, by running steps 01 to 10 on the real input.
"""
import argparse
import datetime
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from preflight_lib import (
    FAIL,
    PASS,
    WARN,
    Check,
    _holds_repo,
    check_command,
    check_conda_env,
    check_conda_prefix,
    check_free_space,
    check_inputs_protected,
    check_machine_facts,
    check_memory,
    check_protected_roots,
    check_repo_root,
    check_snakemake,
    check_tmpdir,
    dotted_get,
    folder_problem,
    report,
    resolve_output_dir,
    yaml_problem,
)

WORKFLOW = "tabflux"
REPO_ROOT = HERE.parent
# Not used here: main checks the Snakemake version only for a workflow that runs on Snakemake.
MIN_SNAKEMAKE = "9.14.6"
# The figures below are in GB. A failure cannot be accepted, so a figure that is too high would lock users out.
# Memory, measured on a small run, the amplicon demo with the random forest alone (144 samples, genus, 16 threads):
# 1.3 GB while a single R process works, 4.9 GB with the 9 workers that tune (steps 13 and 14), 11.7 GB with the 16
# workers of step 19 (SHAP). NEED_MEMORY_GB is what such a run needs with a single worker. WARN_MEMORY_GB: a cut-down
# cFMD run took 7 GB, and more than 16 GB with more SHAP draws (.github/workflows/ci.yml).
NEED_MEMORY_GB = 2
WARN_MEMORY_GB = 16
# Free space at the output folder. The largest run measured, the cFMD case study, wrote 0.57 GB for one level
# (docs/getting-started/installation.md, Table 6).
NEED_OUTPUT_GB = 1
# Free space in TMPDIR. The small run above needed 0.01 GB; larger tables may need more.
NEED_TMPDIR_GB = 1


# ------------------------------------------------------------------ what the run will use
# TabFlux fills in a default for every key that the run config leaves out or leaves blank (tabflux_default_config() in
# R/tabflux_config_helpers.R). The checks need the same defaults, or they would look at something the run does not use.
DEFAULT_LEARNERS = "tabpfn"
DEFAULT_TABPFN_ENVIRONMENT = "tabflux-tabpfn35-gpu"
DEFAULT_TABPFN_VERSION = "v3.5"
DEFAULT_CFMD_CACHE = "input/cfmd_cache"
DEFAULT_CFMD_RELEASE = "v1.3.2"
# How many datasets of a cFMD release have a profile. input.cfmd.datasets: [] means all of them.
CFMD_DATASETS = {"v1.3.2": 107}
# The taxonomic levels at which TabFlux sums the counts to a rank. That needs the taxonomy of every sequence; the
# levels ASV and SGB keep the features of the input as they are.
RANKS = {"phylum", "class", "order", "family", "genus", "species"}
# The file that the tabpfn package (version 9.0.0, conda/tabflux-tabpfn35-gpu.yml) loads for model version v3.5.
TABPFN_35_WEIGHTS = "tabpfn-v3.5-20260909.safetensors"
# The names under which step 02 looks for a Hugging Face token.
HUGGING_FACE_TOKENS = ("HF_TOKEN", "HUGGINGFACE_HUB_TOKEN", "HUGGING_FACE_HUB_TOKEN")


def setting(config: dict, key: str, default: str = ""):
    """The value of a config key such as input.meta_path, or TabFlux's default when the key is missing or blank."""
    value = dotted_get(config, key)
    return default if value is None else value


def first_filled(*values) -> str:
    """The first of the values that is not missing or blank, as text; "" when there is none. Step 02 chooses TabPFN's
    Python and model version like this: first the run config, then the variable (TABPFN_...), then the default."""
    for value in values:
        if value is not None and str(value).strip():
            return str(value)
    return ""


def full_path(value, base: Path) -> Path:
    """A path from the config or from a variable, written in full: ~ is the home folder, a relative path starts at
    base. base is the repository for the input files and analysis/ for TabPFN's Python, as in TabFlux itself."""
    return Path(os.path.join(base, os.path.expanduser(str(value))))


def picked_learners(config: dict) -> list[str]:
    """The learners in methods.pick, which is a YAML list or one line with commas between the names."""
    pick = setting(config, "methods.pick", DEFAULT_LEARNERS)
    entries = pick if isinstance(pick, list) else [pick]
    one_line = ",".join(str(entry) for entry in entries if entry is not None)
    return [name.strip() for name in one_line.split(",") if name.strip()]


def uses_cfmd(config: dict) -> bool:
    """Whether the samples come from cFMD, the public collection of food metagenomes, and not from the user's files."""
    return str(setting(config, "input.source", "files")).lower() == "cfmd"


def read_renviron(path: Path, variables: dict[str, str]) -> None:
    """Add the lines of one .Renviron file (NAME=value) to variables, as R reads them: ${NAME} and ${NAME-default}
    stand for the value of another variable, quotes are removed, NAME="" sets a blank, and a bare NAME= is skipped."""
    def value_of_term(match: re.Match) -> str:
        name, _, default = match[1].partition("-")
        value = variables.get(name.rstrip(":").strip())
        if value is None or (value == "" and name.endswith(":")):  # with ${NAME:-default} a blank counts as not set
            return default
        return value

    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:  # no such file, or it may not be read: R goes on without it
        return
    for line in lines:
        name, equals_sign, value = line.partition("=")
        name, value = name.strip(), value.strip()
        if not equals_sign or name.startswith("#"):
            continue
        for _ in range(value.count("${")):  # once per term, because a default may hold a term of its own
            value = re.sub(r"\$\{([^{}]*)\}", value_of_term, value)
        if name and value:
            variables[name] = re.sub(r"""(["'])(.*?)\1""", r"\2", value)


def run_variables() -> dict[str, str]:
    """The environment variables as step 02 of a run sees them: those of the shell, then the lines of three .Renviron
    files. Where several set a name, the last one wins. These files hold the user's keys: the checks say only whether
    a key is set, and never print it."""
    variables = dict(os.environ)
    for path in (REPO_ROOT / "analysis" / ".Renviron", Path.home() / ".Renviron", REPO_ROOT / ".Renviron"):
        read_renviron(path, variables)
    return variables


# ------------------------------------------------------------------ what TabFlux downloads by itself

def tabpfn_version(config: dict, variables: dict[str, str]) -> str:
    """The TabPFN model version, written as step 02 writes it: 3.5 and V3.5 both become v3.5."""
    version = first_filled(setting(config, "runtime.tabpfn.model_version", DEFAULT_TABPFN_VERSION),
                           variables.get("TABPFN_MODEL_VERSION"), DEFAULT_TABPFN_VERSION).strip().lower()
    return f"v{version}" if version[0].isdigit() else version


def tabpfn_weights_checks(config: dict, variables: dict[str, str]) -> list[Check]:
    """TabPFN's weights (the trained model, a licensed download of its own) are on this machine, or the key that
    downloads them is set. Without both, the run would stop in step 02, or in step 13 after hours of work."""
    name = "TabPFN weights"
    version = tabpfn_version(config, variables)

    # Model versions before 3 come from Hugging Face, and step 02 stops when its token is missing.
    if not version.startswith("v3"):
        if first_filled(*(variables.get(token) for token in HUGGING_FACE_TOKENS)):
            return [Check(name, PASS, f"HF_TOKEN is set, which the {version} weights need")]
        return [Check(name, FAIL, f"the {version} weights need a Hugging Face token, and HF_TOKEN is not set",
                      fix="the user puts HF_TOKEN=<token> into ~/.Renviron, never into the chat, or chooses "
                          "model_version \"v3.5\" and env_name \"tabflux-tabpfn35-gpu\"")]

    # Where the tabpfn package keeps the weights: the first of these three that is given.
    user_cache = first_filled(variables.get("XDG_CACHE_HOME"), Path.home() / ".cache")
    cache = full_path(first_filled(variables.get("TABPFN_MODEL_CACHE_DIR"), Path(user_cache) / "tabpfn"),
                      REPO_ROOT / "analysis")
    if version == "v3.5" and os.path.isfile(cache / TABPFN_35_WEIGHTS):
        return [Check(name, PASS, f"the {version} weights are in {cache}, so no key is needed")]

    # The key: a variable, or a file that the tabpfn package saved. The files are not opened, only their size is read.
    key_files = (Path.home() / ".cache" / "tabpfn" / "auth_token", Path.home() / ".tabpfn" / "token")
    has_key = bool(first_filled(variables.get("TABPFN_TOKEN")))
    has_key = has_key or any(os.path.isfile(path) and os.path.getsize(path) > 0 for path in key_files)
    get_key = ("the user accepts the licence and makes a key on platform.priorlabs.ai, and puts TABPFN_TOKEN=<key> "
               "into ~/.Renviron, never into the chat (docs/getting-started/installation.md, TabPFN weights); or "
               "leave tabpfn out of methods.pick")
    checks = []
    if version != "v3.5":
        # Each model version has a weights file of another name, so this script cannot tell whether it is there.
        if has_key:
            checks.append(Check(name, PASS, f"a TabPFN key is set, which downloads the {version} weights when needed"))
        else:
            checks.append(Check(name, WARN, f"whether the {version} weights are in {cache} is not known, and no TabPFN "
                                            "key is set to download them", fix=get_key))
    elif has_key:
        checks.append(Check(name, WARN, f"the {version} weights are not in {cache}: step 13 downloads them (876 MB) "
                                        "with the key that is set",
                            fix="nothing to do, if the key is still valid and this machine reaches the internet"))
    else:
        checks.append(Check(name, FAIL, f"the {version} weights are not in {cache}, and no TabPFN key is set to "
                                        "download them", fix=get_key))

    # With a key that is refused, the tabpfn package would open a browser, which a run in the background cannot do.
    # It reads the variable like this: every value except these means that no browser is opened.
    if first_filled(variables.get("TABPFN_NO_BROWSER")).strip() in ("", "0", "false", "no", "off"):
        checks.append(Check("TABPFN_NO_BROWSER", WARN, "it is not set to 1: if the key is refused, TabPFN tries to "
                                                       "open a browser, which a run in the background cannot do",
                            fix="the user puts TABPFN_NO_BROWSER=1 into ~/.Renviron"))
    return checks


def cfmd_profiles_check(config: dict) -> Check:
    """The cFMD profiles that the config names are on this machine, in a folder that TabFlux can write to. It downloads
    the missing ones in step 03, which the check of the config runs too, and writes into the folder in every run."""
    release = re.sub(r"[^A-Za-z0-9._-]", "_", str(setting(config, "input.cfmd.ref", DEFAULT_CFMD_RELEASE)))
    cache_dir = str(setting(config, "input.cfmd.cache_dir", DEFAULT_CFMD_CACHE))
    cache = full_path(cache_dir, REPO_ROOT)

    # The folder. TabFlux would take an empty cache_dir for the top of the disk.
    problem = folder_problem(cache / release) if cache_dir else "it is empty"
    if problem:
        return Check("cFMD profiles", FAIL, f"input.cfmd.cache_dir cannot be used: {problem}",
                     fix="name a folder you can write to, or delete the key to use input/cfmd_cache")

    # The profiles: one file per dataset, which begins with the dataset's name.
    ending = "_taxonomic_profiles.tsv"
    there = {path.name.removesuffix(ending) for path in (cache / release).glob("*" + ending)}
    wanted = setting(config, "input.cfmd.datasets", [])
    wanted = wanted if isinstance(wanted, list) else [wanted]
    if wanted:
        all_there = all(str(name) in there for name in wanted)
    else:  # no name means every dataset of the release
        all_there = len(there) == CFMD_DATASETS.get(release)
    if all_there:
        return Check("cFMD profiles", PASS, f"the profiles of release {release} that the config wants are in {cache}")
    return Check("cFMD profiles", WARN, f"{len(there)} dataset(s) of release {release} are in {cache}: the check of "
                                        "the config, or the run, downloads what is missing (5 to 14 MB in all)",
                 fix="ask the user before the check or the run downloads them, and whether that folder is right")


def database_checks(config: dict) -> list[Check]:
    """What a run needs and TabFlux downloads by itself: TabPFN's weights and the cFMD profiles. Nothing here is
    fetched by hand."""
    if not config:  # the config could not be read: main reports that
        return []
    checks = []
    if "tabpfn" in picked_learners(config):
        checks += tabpfn_weights_checks(config, run_variables())
    if uses_cfmd(config):
        checks.append(cfmd_profiles_check(config))
    return checks or [Check("databases", PASS, "this config needs no download: no tabpfn in methods.pick and no cFMD "
                                               "input")]


# ------------------------------------------------------------------ the programs

def rscript_check() -> Check:
    """Rscript, which runs the wrapper and every step, is the one of the conda environment tabflux-r: R 4.5, with
    the packages that conda/install_r_packages.R put there. Another R may lack them, or hold other versions."""
    activate = ("conda activate tabflux-r, then start Claude Code again (conda/README.md says how to make the "
                "environment)")
    check = check_command("Rscript", "it runs the wrapper and every step")
    if check.status == FAIL:
        check.fix = activate
        return check

    rscript = shutil.which("Rscript")
    try:
        answer = subprocess.run([rscript, "--version"], capture_output=True, text=True, timeout=60)
        found = re.search(r"version (\d+\.\d+\.\d+)", answer.stdout + answer.stderr)
    except (OSError, subprocess.SubprocessError):
        found = None
    version = found[1] if found else "of an unknown version"

    problems = []
    if not version.startswith("4.5."):
        problems.append("TabFlux is made for R 4.5")
    environment = os.environ.get("CONDA_PREFIX")  # the folder of the active conda environment
    if not environment:
        problems.append("no conda environment is active")
    elif not Path(rscript).resolve().is_relative_to(Path(environment).resolve()):
        problems.append(f"it is not the R of the active conda environment {environment}")
    if problems:
        return Check("Rscript", WARN, f"{rscript} is R {version}: {' and '.join(problems)}", fix=activate)
    return Check("Rscript", PASS, f"R {version} of the active conda environment")


def quarto_check() -> Check:
    """Quarto, which builds the HTML report after the last step. The wrapper stops at once without it."""
    check = check_command("quarto", "it builds the report")
    if check.status == FAIL:
        check.fix = "conda activate tabflux-r, then start Claude Code again"
    return check


def named_environment_folder(environment: str, variables: dict[str, str]) -> Path | None:
    """The folder of a conda environment of which only the name is known, looked up as step 02 does it
    (tabflux_detect_conda_root() in R/tabflux_config_helpers.R): in envs/ of the conda that CONDA_EXE names, then in
    envs/ of the conda on the PATH. None when neither holds it."""
    for program in (variables.get("CONDA_EXE"), shutil.which("conda")):
        if program:
            conda_root = Path(os.path.realpath(program)).parent.parent  # the program is <conda root>/bin/conda
            folder = conda_root / "envs" / environment
            if os.path.isdir(folder):
                return folder
    return None


def tabpfn_python_check(config: dict, variables: dict[str, str]) -> Check:
    """TabPFN's Python is there. Step 02 takes the first of these that is given (resolve_tabpfn_runtime() in
    scripts/steps/02_methods_and_libraries.R): the program named in the config, the one in TABPFN_PYTHON, or
    bin/python of the conda environment env_name. env_name is a folder, or a name below <conda root>/envs/."""
    steps_folder = REPO_ROOT / "analysis"  # the steps run here, so a relative path starts here
    from_config = first_filled(setting(config, "runtime.tabpfn.python"))
    from_variable = first_filled(variables.get("TABPFN_PYTHON"))
    environment = first_filled(setting(config, "runtime.tabpfn.env_name", DEFAULT_TABPFN_ENVIRONMENT),
                               variables.get("TABPFN_ENV_NAME"), DEFAULT_TABPFN_ENVIRONMENT)
    conda_root = first_filled(setting(config, "runtime.tabpfn.conda_root"), variables.get("TABPFN_CONDA_ROOT"))

    if from_config:
        chosen_by, python = "runtime.tabpfn.python", full_path(from_config, steps_folder)
    elif from_variable:
        chosen_by, python = "TABPFN_PYTHON", full_path(from_variable, steps_folder)
    elif os.path.isdir(full_path(environment, steps_folder)):
        chosen_by, python = "runtime.tabpfn.env_name", full_path(environment, steps_folder) / "bin" / "python"
    elif conda_root:
        chosen_by = "runtime.tabpfn.env_name and the conda root"
        python = full_path(conda_root, steps_folder) / "envs" / environment / "bin" / "python"
    else:  # only a name is known
        folder = named_environment_folder(environment, variables)
        if folder is None:  # does conda know the name at all?
            check = check_conda_env(environment, "TabPFN runs in it")
            if check.status == PASS:  # yes, but in another folder, such as ~/.conda/envs
                check.status = WARN
                check.message = f"{check.message}, where TabFlux may not find it by its name"
                check.fix = "give its full folder in runtime.tabpfn.env_name"
            elif check.status == FAIL:
                check.fix = ("the user makes the environment (conda/README.md has the command), or "
                             "runtime.tabpfn.env_name gives the name or the full folder of one that exists")
            return check
        chosen_by, python = "runtime.tabpfn.env_name", folder / "bin" / "python"

    if os.path.isfile(python):
        return Check("TabPFN's Python", PASS, f"found at {python} (chosen by {chosen_by})")
    return Check("TabPFN's Python", FAIL, f"there is no {python} (chosen by {chosen_by})",
                 fix=f"correct {chosen_by}, or make the environment (conda/README.md has the command)")


def gpu_check() -> Check:
    """An NVIDIA GPU, which only TabPFN uses. nvidia-smi is the program that lists the GPUs of the machine."""
    try:
        answer = subprocess.run(["nvidia-smi", "-L"], capture_output=True, text=True, timeout=60)
        n_gpus = sum(line.startswith("GPU ") for line in answer.stdout.splitlines()) if answer.returncode == 0 else 0
    except (OSError, subprocess.SubprocessError):
        n_gpus = 0
    if n_gpus:
        return Check("GPU", PASS, f"{n_gpus} NVIDIA GPU(s) for TabPFN")
    return Check("GPU", WARN, "nvidia-smi finds no GPU on this machine: TabPFN then takes several times as long",
                 fix="use a machine with an NVIDIA GPU, leave tabpfn out of methods.pick, or accept the longer run")


# ------------------------------------------------------------------ the run config

def missing_files(config: dict, keys: list[str]) -> list[str]:
    """What is wrong with the files that these config keys name, one text per key; empty when all files are there and
    can be read."""
    problems = []
    for key in keys:
        value = str(setting(config, key))
        if not value:
            problems.append(f"{key} is empty")
        elif not os.path.isfile(full_path(value, REPO_ROOT)):
            problems.append(f"{key} names a file that does not exist: {value}")
        elif not os.access(full_path(value, REPO_ROOT), os.R_OK):
            problems.append(f"{key} names a file that you may not read: {value}")
    return problems


def files_check(name: str, config: dict, keys: list[str]) -> Check:
    """One result for all the files that belong together, such as the count table, its taxonomy and the metadata."""
    problems = missing_files(config, keys)
    if problems:
        return Check(name, FAIL, "; ".join(problems),
                     fix="correct the path in the run config (a relative path starts at the repository), or get the "
                         "right to read the file")
    return Check(name, PASS, f"the files of {', '.join(keys)} exist and can be read")


def input_files_check(config: dict) -> Check:
    """The user's own training tables, in one of two layouts: a count table with a taxonomy table, or one combined
    table. Both come with the metadata, which holds the classes. Step 03 stops when both layouts are given."""
    has_counts = str(setting(config, "input.counts_path")) != ""
    has_taxa = str(setting(config, "input.taxa_path")) != ""
    has_combined_table = str(setting(config, "input.asv_path")) != ""
    if has_counts and has_taxa and has_combined_table:
        return Check("input files", FAIL, "two layouts are set: input.counts_path with input.taxa_path, and "
                                          "input.asv_path",
                     fix="keep one of them and set the keys of the other to \"\"")
    if has_counts and has_taxa:
        return files_check("input files", config, ["input.counts_path", "input.taxa_path", "input.meta_path"])
    if has_combined_table:
        return files_check("input files", config, ["input.asv_path", "input.meta_path"])
    return Check("input files", FAIL, "no training table is set",
                 fix="set input.counts_path and input.taxa_path, or input.asv_path for one combined table")


def external_test_check(config: dict) -> Check | None:
    """The files of the external test set, samples of another study that the final models are scored on; None when the
    config has none. Step 18 reads them after all the training, so a wrong path is better found now. At a rank such as
    genus, its counts are summed like those of the training data, which needs its taxonomy table."""
    if not str(setting(config, "input.test_counts_path")):
        return None
    levels = setting(config, "dataset.tax_level")
    levels = levels if isinstance(levels, list) else [levels]
    needs_taxonomy = any(str(level).strip().lower() in RANKS for level in levels)
    keys = ["input.test_counts_path", "input.test_meta_path"]
    if needs_taxonomy or str(setting(config, "input.test_taxa_path")):
        keys.append("input.test_taxa_path")
    return files_check("external test set", config, keys)


def run_date_check(config: dict) -> Check:
    """output.run_date is a date. It is the first part of the run folder's name. An empty one means today, so a run
    that is resumed on a later day would not find its own folder and would start from zero."""
    value = dotted_get(config, "output.run_date")
    text = "" if value is None else str(value)  # Python's YAML reader makes a date of 2027-01-31 without quotes
    try:
        is_date = datetime.date.fromisoformat(text).isoformat() == text
    except ValueError:
        is_date = False
    if is_date:
        return Check("output.run_date", PASS, text)
    return Check("output.run_date", FAIL, f"{text!r} is not a date written as YYYY-MM-DD" if text else "it is empty",
                 fix="set it to today's date for a new run, or to the date at the start of the existing "
                     "*_saved_learners folder to resume that run")


def container_path_check(config: dict, container_root: Path = Path("/work")) -> Check:
    """No folder that TabFlux writes to is a path of the container. The demo configs name /work/out, which exists only
    in the container image; the paths are fine where /work is there and can be written to."""
    folders = {"output.dir": setting(config, "output.dir")}
    if uses_cfmd(config):
        folders["input.cfmd.cache_dir"] = setting(config, "input.cfmd.cache_dir", DEFAULT_CFMD_CACHE)
    container_paths = []
    for key, value in folders.items():
        folder = full_path(value, REPO_ROOT)
        is_in_container = folder == container_root or container_root in folder.parents
        if is_in_container and not (container_root.is_dir() and folder_problem(folder) is None):
            container_paths.append(f"{key}: {value}")
    if container_paths:
        return Check("container path", FAIL, "; ".join(container_paths),
                     fix="this is the container's path; choose a folder on this machine")
    return Check("container path", PASS, f"{' and '.join(folders)}: no path that exists only in the container")


def token_in_config_check(config: dict) -> Check:
    """No Hugging Face token stands in the run config: every run record keeps a copy of the config, and configs get
    shared. The value is never printed."""
    if str(setting(config, "runtime.tabpfn.hf_token")).strip():
        return Check("runtime.tabpfn.hf_token", FAIL, "the run config holds a token (not shown)",
                     fix="the user moves it to ~/.Renviron as HF_TOKEN=<token>, and sets the key to \"\"")
    return Check("runtime.tabpfn.hf_token", PASS, "the run config holds no token")


def workflow_checks(config: dict, args) -> list[Check]:
    """TabFlux's own rules: the programs, the input files, the keys of the config that go wrong most often, and for
    TabPFN its Python and the GPU."""
    if not config:  # the config could not be read: main reports that
        return []
    checks = [rscript_check(), quarto_check()]
    if not uses_cfmd(config):
        checks.append(input_files_check(config))
    external_test = external_test_check(config)
    if external_test is not None:
        checks.append(external_test)
    checks += [run_date_check(config), container_path_check(config), token_in_config_check(config)]
    if "tabpfn" in picked_learners(config):
        checks += [tabpfn_python_check(config, run_variables()), gpu_check()]
    return checks


def load_monitor_values() -> tuple[str, int | None, list[str], str | None, str, list[str], list[Check]]:
    """The output folder key, the TMPDIR length limit, the input folder keys, launch.sdm, the engine and run_files
    from monitor.yaml next to this file. The engine is command when the file says so, else snakemake."""
    path = HERE / "monitor.yaml"
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        return "directories.output_dir", None, [], None, "snakemake", [], [
            Check("monitor.yaml", FAIL, f"cannot be read: {exc}", fix="copy tools/monitor.yaml.example to tools/monitor.yaml and fill it")]
    launch = data.get("launch") if isinstance(data, dict) else None
    launch = launch if isinstance(launch, dict) else {}
    key = launch.get("output_dir_key") or "directories.output_dir"
    limit = launch.get("tmpdir_max_length")
    inputs = launch.get("input_dir_keys")
    inputs = [k for k in inputs if isinstance(k, str) and k.strip()] if isinstance(inputs, list) else []
    sdm = launch.get("sdm")
    engine = "command" if launch.get("engine") == "command" else "snakemake"
    files = data.get("run_files") if isinstance(data, dict) else None
    files = [f for f in files if isinstance(f, str) and f.strip()] if isinstance(files, list) else []
    return (key, limit if isinstance(limit, int) else None, inputs, sdm if isinstance(sdm, str) else None, engine,
            files, [])


def load_config(path: Path) -> tuple[dict, list[Check]]:
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, ValueError, yaml.YAMLError) as exc:  # a ValueError: not UTF-8, or an impossible date
        return {}, [Check("run config", FAIL, f"{path} cannot be read: {yaml_problem(exc)}", fix="give the path of a valid YAML run config")]
    if not isinstance(data, dict):
        return {}, [Check("run config", FAIL, f"{path} is not a YAML mapping", fix="give the path of a valid YAML run config")]
    return data, []


def output_space_check(config: dict, output_key: str, engine: str, run_files: list[str]) -> Check:
    """The free space at the output folder. With the command engine FAIL when that folder is or contains the
    repository, or a path in run_files, where the skills write the run configs: the run record would lie in it,
    and the guard blocks every edit under a folder that holds one. A folder of its own below such a path is fine.
    FAIL there too when this user cannot make the folder or write to it."""
    absent = object()  # tells a missing key from an empty value
    value = dotted_get(config, output_key, absent)
    command = engine == "command"  # there an empty value is the repository, as launch.py reads it
    if value is absent or (not command and not value):
        fix = f"set {output_key} in the run config"
        if command:
            fix += " to a folder of its own for this run, or correct launch.output_dir_key in tools/monitor.yaml"
        return Check("output folder", FAIL, f"the config has no value for {output_key}", fix=fix)
    if command:
        try:
            output = resolve_output_dir(value, REPO_ROOT)
        except ValueError as exc:
            return Check("output folder", FAIL, f"{output_key} {exc}", fix=f"set {output_key} to a folder path")
        if _holds_repo(str(output), REPO_ROOT):
            what = "is the repository" if output == REPO_ROOT else f"contains the repository {REPO_ROOT}"
            if not value:
                what += ", because the key has no value (a ~ without quotes counts as none)"
            return Check("output folder", FAIL,
                         f"{output_key}: {output} {what}. The run record would lie there, and the guard protects "
                         "every folder that holds a run record: from then on the guard would block every edit and "
                         "write in the repository, and the record must not be deleted",
                         fix=f"set {output_key} to a folder of its own for this run: a new one, outside the "
                             "repository or in a folder that git ignores")
        for entry in run_files:
            if _holds_repo(str(output), REPO_ROOT / entry):
                what = "is" if output == (REPO_ROOT / entry).resolve() else "contains"
                return Check("output folder", FAIL,
                             f"{output_key}: {output} {what} {entry}, where the skills write the run configs (run_files "
                             "in tools/monitor.yaml). The run record would lie there, and the guard protects every "
                             "folder that holds a run record: from then on the guard would block every new run "
                             "config there, and the record must not be deleted",
                             fix=f"set {output_key} to a folder of its own for this run: a new one, outside the "
                                 "repository or in a folder that git ignores")
        problem = folder_problem(output)
        if problem:
            return Check("output folder", FAIL, f"{output_key}: {output} cannot be used: {problem}",
                         fix=f"set {output_key} to a folder you can write to")
    else:
        output = Path(str(value))
        if not output.is_absolute():
            output = REPO_ROOT / output
    return check_free_space(output, NEED_OUTPUT_GB, "output folder")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=f"Pre-launch checks for {WORKFLOW}.")
    parser.add_argument("--config", type=Path, required=True, help="the run config (YAML)")
    parser.add_argument("--json", action="store_true", help="print JSON instead of text")
    parser.add_argument("--databases-only", action="store_true", help="check only the databases")
    args = parser.parse_args(argv)

    config, checks = load_config(args.config)
    if args.databases_only:
        return report(checks + database_checks(config), WORKFLOW, args.json)

    output_key, tmpdir_limit, input_keys, sdm, engine, run_files, monitor_checks = load_monitor_values()
    facts, facts_check = check_machine_facts()
    checks += monitor_checks
    if facts_check is not None:
        checks.append(facts_check)
    else:
        checks.append(check_protected_roots(facts, repo=REPO_ROOT))
        if input_keys:
            checks += check_inputs_protected(config, input_keys, facts, REPO_ROOT)
        conda_check = check_conda_prefix(facts, sdm)
        if conda_check is not None:
            checks.append(conda_check)
    checks.append(check_repo_root(REPO_ROOT))
    if engine == "snakemake":
        checks.append(check_snakemake(MIN_SNAKEMAKE))
    checks.append(check_command("screen", "launch.py starts the run in a detached screen session"))
    checks.append(check_tmpdir(tmpdir_limit, NEED_TMPDIR_GB, tmpdir=None))
    checks.append(check_memory(NEED_MEMORY_GB, WARN_MEMORY_GB))
    checks.append(output_space_check(config, output_key, engine, run_files))
    checks += database_checks(config)
    checks += workflow_checks(config, args)
    return report(checks, WORKFLOW, args.json)


if __name__ == "__main__":
    sys.exit(main())
