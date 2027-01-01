"""Tests of TabFlux's own checks in tools/preflight.py, without R, conda, a GPU or real data.

Each test builds what one check looks at in a temporary folder (see toy_machine below), runs the check and compares its
result: PASS, WARN or FAIL. The checks shared with other workflows are tested in test_preflight_lib.py.
"""
import datetime
import json
import os
import shlex
from types import SimpleNamespace

import preflight
import pytest

SECRET = "toy-key-that-must-never-be-printed"


@pytest.fixture
def toy_machine(tmp_path, monkeypatch):
    """A machine of empty folders: the repository with its analysis/ folder, a home folder, and a folder of programs
    that is the whole PATH, so that no real program is found. No variable that TabFlux or TabPFN reads is set."""
    machine = SimpleNamespace(repo=tmp_path / "TabFlux", home=tmp_path / "home",
                              programs=tmp_path / "environment" / "bin")
    for folder in (machine.repo / "analysis", machine.home, machine.programs):
        folder.mkdir(parents=True)
    monkeypatch.setattr(preflight, "REPO_ROOT", machine.repo)
    for name in list(os.environ):
        if name.startswith(("TABPFN_", "HF_", "HUGGING", "XDG_", "CONDA_")):
            monkeypatch.delenv(name)
    monkeypatch.setenv("HOME", str(machine.home))
    monkeypatch.setenv("PATH", str(machine.programs))
    return machine


def add_program(machine, name, output="", exit_status=0):
    """Put a stand-in for a program on the PATH: a shell script that prints output and ends with exit_status."""
    program = machine.programs / name
    program.write_text(f"#!/bin/sh\nprintf '%s\\n' {shlex.quote(output)}\nexit {exit_status}\n")
    program.chmod(0o755)


def add_file(path, text="toy\n"):
    """Make a small file, and the folders above it."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


# ------------------------------------------------------------------ reading the config and the variables

@pytest.mark.parametrize("config, learners", [
    ({}, ["tabpfn"]),                                              # a missing key has TabFlux's default
    ({"methods": {"pick": None}}, ["tabpfn"]),                     # and so has a key left blank
    ({"methods": {"pick": ["ranger", "tabpfn"]}}, ["ranger", "tabpfn"]),
    ({"methods": {"pick": ["ranger", None]}}, ["ranger"]),
    ({"methods": {"pick": "ranger, glmnet"}}, ["ranger", "glmnet"]),  # one line with commas
    ({"methods": {"pick": []}}, []),
])
def test_picked_learners(config, learners):
    assert preflight.picked_learners(config) == learners


# The lines of a .Renviron file and the value that R gives the variable X then; None: R leaves it unset. R 4.5.3's
# readRenviron() gave these values.
@pytest.mark.parametrize("line, value", [
    ("X=plain", "plain"),
    ("  X = spaces around  ", "spaces around"),
    ('X="double quotes"', "double quotes"),
    ("X='single quotes'", "single quotes"),
    ('X="it\'s"', "it's"),
    ("X=a=b=c", "a=b=c"),
    ("X=value # with a comment", "value # with a comment"),
    ('X=""', ""),
    ("X=", None),
    ("#X=comment", None),
    ("X without the sign", None),
    ("X=${SHELL_VALUE}", "shell"),
    ('X="${SHELL_VALUE}/folder"', "shell/folder"),
    ("X=${NOT_SET}", None),
    ("X=${NOT_SET-default}", "default"),
    ("X=${NOT_SET:-default}", "default"),
    ("X=${NOT_SET-${SHELL_VALUE}}", "shell"),
    ("X=${BLANK-default}", None),
    ("X=${BLANK:-default}", "default"),
    ("X=$SHELL_VALUE", "$SHELL_VALUE"),
])
def test_read_renviron_reads_a_line_as_r_does(tmp_path, line, value):
    variables = {"SHELL_VALUE": "shell", "BLANK": ""}
    preflight.read_renviron(add_file(tmp_path / ".Renviron", line + "\n"), variables)
    assert variables.get("X") == value


def test_run_variables_take_the_last_file_that_sets_a_name(toy_machine, monkeypatch):
    for name in ("ONE", "TWO", "THREE", "FOUR", "FIVE", "SIX"):
        monkeypatch.setenv(name, "shell")
    add_file(toy_machine.repo / "analysis" / ".Renviron", "TWO=analysis\nTHREE=analysis\nFOUR=analysis\n")
    add_file(toy_machine.home / ".Renviron", "THREE=home\nFOUR=home\nFIVE=\"\"\n")
    add_file(toy_machine.repo / ".Renviron", "FOUR=repository\nSIX=\n")
    variables = preflight.run_variables()
    assert [variables[name] for name in ("ONE", "TWO", "THREE", "FOUR")] == ["shell", "analysis", "home", "repository"]
    assert variables["FIVE"] == ""      # NAME="" replaces a value with a blank
    assert variables["SIX"] == "shell"  # a bare NAME= is skipped


# ------------------------------------------------------------------ R and Quarto

def test_rscript_of_the_active_environment_passes(toy_machine, monkeypatch):
    add_program(toy_machine, "Rscript", "Rscript (R) version 4.5.3 (2026-03-11)")
    monkeypatch.setenv("CONDA_PREFIX", str(toy_machine.programs.parent))
    check = preflight.rscript_check()
    assert check.status == "PASS" and "4.5.3" in check.message


@pytest.mark.parametrize("answer, environment, reason", [
    ("Rscript (R) version 4.6.2 (2026-10-29)", "here", "made for R 4.5"),
    ("no version in this answer", "here", "unknown version"),
    ("Rscript (R) version 4.5.3 (2026-03-11)", "elsewhere", "not the R of the active conda environment"),
    ("Rscript (R) version 4.5.3 (2026-03-11)", None, "no conda environment is active"),
])
def test_another_rscript_gives_a_warning(toy_machine, tmp_path, monkeypatch, answer, environment, reason):
    add_program(toy_machine, "Rscript", answer)
    if environment:
        folder = toy_machine.programs.parent if environment == "here" else tmp_path / "other_environment"
        monkeypatch.setenv("CONDA_PREFIX", str(folder))
    check = preflight.rscript_check()
    assert check.status == "WARN" and reason in check.message and "conda activate tabflux-r" in check.fix


def test_missing_programs_fail(toy_machine):
    for check in (preflight.rscript_check(), preflight.quarto_check()):
        assert check.status == "FAIL" and "conda activate tabflux-r" in check.fix
    add_program(toy_machine, "quarto")
    assert preflight.quarto_check().status == "PASS"


# ------------------------------------------------------------------ the input files

def test_input_files_in_both_layouts(toy_machine):
    for name in ("counts.csv.gz", "taxa.csv.gz", "meta.csv", "combined.txt"):
        add_file(toy_machine.repo / "input" / name)
    two_tables = {"counts_path": "input/counts.csv.gz", "taxa_path": "input/taxa.csv.gz", "meta_path": "input/meta.csv"}
    combined = {"asv_path": str(toy_machine.repo / "input" / "combined.txt"), "meta_path": "input/meta.csv"}
    assert preflight.input_files_check({"input": two_tables}).status == "PASS"
    assert preflight.input_files_check({"input": combined | {"counts_path": ""}}).status == "PASS"
    both = preflight.input_files_check({"input": two_tables | combined})
    assert both.status == "FAIL" and "two layouts" in both.message


@pytest.mark.parametrize("keys, text", [
    ({}, "no training table"),
    ({"counts_path": "counts.csv", "meta_path": "meta.csv"}, "no training table"),  # its taxonomy table is missing
    ({"asv_path": "combined.txt"}, "input.meta_path is empty"),
    ({"asv_path": "combined.txt", "meta_path": "lost.csv"}, "input.meta_path names a file that does not exist: lost"),
    ({"asv_path": "combined.txt", "meta_path": "input"}, "input.meta_path names a file"),  # a folder is no file
])
def test_missing_input_files_fail(toy_machine, keys, text):
    add_file(toy_machine.repo / "combined.txt")
    (toy_machine.repo / "input").mkdir()
    check = preflight.input_files_check({"input": keys})
    assert check.status == "FAIL" and text in check.message


@pytest.mark.skipif(os.geteuid() == 0, reason="the administrator may read everything")
def test_an_input_file_that_may_not_be_read_fails(toy_machine):
    add_file(toy_machine.repo / "combined.txt").chmod(0o000)
    add_file(toy_machine.repo / "meta.csv")
    check = preflight.input_files_check({"input": {"asv_path": "combined.txt", "meta_path": "meta.csv"}})
    assert check.status == "FAIL" and "input.asv_path names a file that you may not read" in check.message


def test_an_input_path_may_start_at_the_home_folder(toy_machine):
    add_file(toy_machine.home / "data" / "combined.txt")
    add_file(toy_machine.home / "data" / "meta.csv")
    config = {"input": {"asv_path": "~/data/combined.txt", "meta_path": "~/data/meta.csv"}}
    assert preflight.input_files_check(config).status == "PASS"


@pytest.mark.parametrize("level, needs_taxonomy", [
    ("", False), ("ASV", False), ("genus", True), (" Species ", True), (["asv", "family"], True), (["ASV"], False),
])
def test_an_external_test_set_needs_its_taxonomy_at_a_rank(toy_machine, level, needs_taxonomy):
    add_file(toy_machine.repo / "test_counts.csv")
    add_file(toy_machine.repo / "test_meta.csv")
    config = {"input": {"test_counts_path": "test_counts.csv", "test_meta_path": "test_meta.csv"},
              "dataset": {"tax_level": level}}
    assert preflight.external_test_check(config).status == ("FAIL" if needs_taxonomy else "PASS")
    add_file(toy_machine.repo / "test_taxa.csv")
    config["input"]["test_taxa_path"] = "test_taxa.csv"
    assert preflight.external_test_check(config).status == "PASS"


def test_an_external_test_set_that_is_not_there(toy_machine):
    assert preflight.external_test_check({}) is None
    check = preflight.external_test_check({"input": {"test_counts_path": "lost.csv"}})
    assert check.status == "FAIL" and "lost.csv" in check.message and "input.test_meta_path is empty" in check.message


# ------------------------------------------------------------------ the keys that go wrong most often

@pytest.mark.parametrize("value, status", [
    ("2027-01-31", "PASS"),
    (datetime.date(2027, 1, 31), "PASS"),  # what Python's YAML reader makes of a date without quotes
    (None, "FAIL"), ("", "FAIL"),          # empty means today
    ("2027-1-31", "FAIL"), ("20270131", "FAIL"), ("31.01.2027", "FAIL"), ("2027-02-30", "FAIL"),
    (datetime.datetime(2027, 1, 31, 12, 0), "FAIL"),
])
def test_run_date(value, status):
    check = preflight.run_date_check({"output": {"run_date": value}})
    assert check.status == status
    assert status == "PASS" or "*_saved_learners folder to resume that run" in check.fix


def test_a_run_date_that_the_config_does_not_have():
    assert preflight.run_date_check({"output": {"dir": "x"}}).status == "FAIL"


def test_a_container_path_fails_on_a_machine_without_the_container(toy_machine, tmp_path):
    work = tmp_path / "work"  # stands for /work, which this machine does not have
    demo = {"output": {"dir": str(work / "out")}}
    check = preflight.container_path_check(demo, container_root=work)
    assert check.status == "FAIL" and check.fix == "this is the container's path; choose a folder on this machine"
    assert preflight.container_path_check({"output": {"dir": str(work)}}, container_root=work).status == "FAIL"

    # The cFMD cache folder counts only for a config that reads cFMD.
    cache = {"output": {"dir": "out"}, "input": {"cfmd": {"cache_dir": str(work / "cache")}}}
    assert preflight.container_path_check(cache, container_root=work).status == "PASS"
    cache["input"]["source"] = "cfmd"
    check = preflight.container_path_check(cache, container_root=work)
    assert check.status == "FAIL" and "input.cfmd.cache_dir" in check.message

    # Folders beside it whose name only begins like it are not the container's.
    assert preflight.container_path_check({"output": {"dir": f"{work}space/out"}}, container_root=work).status == "PASS"


def test_a_container_path_passes_in_the_container(toy_machine, tmp_path):
    work = tmp_path / "work"
    work.mkdir()
    assert preflight.container_path_check({"output": {"dir": str(work / "out")}}, container_root=work).status == "PASS"


@pytest.mark.skipif(os.geteuid() == 0, reason="the administrator may write everywhere")
def test_a_container_path_fails_where_work_may_not_be_written(toy_machine, tmp_path):
    work = tmp_path / "work"
    work.mkdir(mode=0o555)
    assert preflight.container_path_check({"output": {"dir": str(work / "out")}}, container_root=work).status == "FAIL"


def test_a_token_in_the_config_fails_and_is_not_printed():
    check = preflight.token_in_config_check({"runtime": {"tabpfn": {"hf_token": SECRET}}})
    assert check.status == "FAIL" and SECRET not in check.message + check.fix
    for blank in ({}, {"runtime": {"tabpfn": {"hf_token": ""}}}, {"runtime": {"tabpfn": {"hf_token": None}}}):
        assert preflight.token_in_config_check(blank).status == "PASS"


# ------------------------------------------------------------------ TabPFN's Python and the GPU

def tabpfn_python(**keys):
    """The result for a config whose runtime.tabpfn section holds these keys."""
    return preflight.tabpfn_python_check({"runtime": {"tabpfn": keys}}, preflight.run_variables())


def test_each_source_of_tabpfns_python(toy_machine, tmp_path, monkeypatch):
    """From the last source to the first: each one found wins over those before it."""
    # 5. Only a name, here the default one: conda is asked for the environment.
    conda_root = tmp_path / "conda"
    environment = conda_root / "envs" / "tabflux-tabpfn35-gpu"
    add_program(toy_machine, "conda", json.dumps(
        {"envs": [str(environment)], "envs_dirs": [str(conda_root / "envs")], "root_prefix": str(conda_root)}))
    check = tabpfn_python()  # conda knows it, but it does not lie below the folder of that conda
    assert check.status == "WARN" and str(environment) in check.message and "full folder" in check.fix
    assert tabpfn_python(env_name="not_there").status == "FAIL"
    python = add_file(environment / "bin" / "python")
    add_file(conda_root / "bin" / "conda")
    monkeypatch.setenv("CONDA_EXE", str(conda_root / "bin" / "conda"))
    assert tabpfn_python().status == "PASS"
    add_file(toy_machine.programs.parent / "envs" / "of_the_path" / "bin" / "python")
    assert tabpfn_python(env_name="of_the_path").status == "PASS"  # held by the conda on the PATH, not by CONDA_EXE's
    monkeypatch.delenv("CONDA_EXE")
    python.unlink()

    # 4. The name below a given conda root: the variable first, then the config.
    monkeypatch.setenv("TABPFN_CONDA_ROOT", str(conda_root))
    assert tabpfn_python().status == "FAIL"  # its Python is missing
    add_file(environment / "bin" / "python")
    assert tabpfn_python().status == "PASS"
    assert tabpfn_python(conda_root=str(tmp_path / "other_conda")).status == "FAIL"

    # 3. env_name is a folder that exists.
    folder = tmp_path / "environment_folder"
    add_file(folder / "bin" / "python")
    check = tabpfn_python(env_name=str(folder))
    assert check.status == "PASS" and str(folder) in check.message

    # 2. The variable TABPFN_PYTHON.
    monkeypatch.setenv("TABPFN_PYTHON", str(tmp_path / "lost_python"))
    check = tabpfn_python(env_name=str(folder))
    assert check.status == "FAIL" and "TABPFN_PYTHON" in check.message

    # 1. The Python named in the config.
    python = add_file(tmp_path / "my_python")
    check = tabpfn_python(env_name=str(folder), python=str(python))
    assert check.status == "PASS" and "runtime.tabpfn.python" in check.message


@pytest.mark.skipif(os.geteuid() == 0, reason="the administrator may enter every folder")
def test_an_environment_in_a_folder_that_may_not_be_entered_fails(toy_machine, tmp_path):
    locked = tmp_path / "locked"
    add_file(locked / "environment" / "bin" / "python")
    locked.chmod(0o000)
    check = tabpfn_python(env_name=str(locked / "environment"))
    locked.chmod(0o755)
    assert check.status == "FAIL"


def test_a_relative_tabpfn_python_starts_at_the_folder_of_the_steps(toy_machine):
    add_file(toy_machine.repo / "analysis" / "venv" / "bin" / "python")
    assert tabpfn_python(python="venv/bin/python").status == "PASS"
    assert tabpfn_python(env_name="venv").status == "PASS"
    assert tabpfn_python(python="analysis/venv/bin/python").status == "FAIL"


def test_the_variable_tabpfn_env_name_counts_only_when_the_config_sets_a_blank(toy_machine, tmp_path, monkeypatch):
    monkeypatch.setenv("TABPFN_CONDA_ROOT", str(tmp_path / "conda"))
    monkeypatch.setenv("TABPFN_ENV_NAME", "from_the_variable")
    add_file(tmp_path / "conda" / "envs" / "from_the_variable" / "bin" / "python")
    assert tabpfn_python(env_name="").status == "PASS"
    assert tabpfn_python(env_name=None).status == "FAIL"  # a key left blank has the default name
    assert tabpfn_python().status == "FAIL"


def test_gpu(toy_machine):
    assert preflight.gpu_check().status == "WARN"  # no nvidia-smi
    add_program(toy_machine, "nvidia-smi", "GPU 0: Toy GPU (UUID: GPU-0)\nGPU 1: Toy GPU (UUID: GPU-1)")
    check = preflight.gpu_check()
    assert check.status == "PASS" and check.message.startswith("2 ")
    add_program(toy_machine, "nvidia-smi", "NVIDIA-SMI has failed", exit_status=9)
    assert preflight.gpu_check().status == "WARN"


# ------------------------------------------------------------------ TabPFN's weights and key, and cFMD

def weights(**keys):
    """{name of the check: its status} for a config whose runtime.tabpfn section holds these keys. No text of a check
    may hold the toy key."""
    checks = preflight.tabpfn_weights_checks({"runtime": {"tabpfn": keys}}, preflight.run_variables())
    assert not any(SECRET in check.message + check.fix for check in checks)
    return {check.name: check.status for check in checks}


@pytest.mark.parametrize("variable, folder", [
    (None, ".cache/tabpfn"), ("XDG_CACHE_HOME", "my_cache/tabpfn"), ("TABPFN_MODEL_CACHE_DIR", "my_cache"),
])
def test_cached_weights_need_no_key(toy_machine, monkeypatch, variable, folder):
    if variable:
        monkeypatch.setenv(variable, str(toy_machine.home / "my_cache"))
    assert weights() == {"TabPFN weights": "FAIL", "TABPFN_NO_BROWSER": "WARN"}
    add_file(toy_machine.home / folder / "tabpfn-v3.5-20260909.safetensors")
    for version in ("v3.5", "V3.5", 3.5, None):  # all of them mean v3.5
        assert weights(model_version=version) == {"TabPFN weights": "PASS"}


def test_a_key_downloads_the_weights(toy_machine, monkeypatch):
    monkeypatch.setenv("TABPFN_NO_BROWSER", "1")
    assert weights() == {"TabPFN weights": "FAIL"}

    # The key comes from the variable, also through a .Renviron file, or from one of two files of the tabpfn package.
    renviron = add_file(toy_machine.home / ".Renviron", f"TABPFN_TOKEN={SECRET}\n")
    assert weights() == {"TabPFN weights": "WARN"}
    renviron.write_text('TABPFN_TOKEN=""\n')
    assert weights() == {"TabPFN weights": "FAIL"}
    for key_file in (toy_machine.home / ".cache" / "tabpfn" / "auth_token", toy_machine.home / ".tabpfn" / "token"):
        add_file(key_file, "")
        assert weights() == {"TabPFN weights": "FAIL"}  # an empty file holds no key
        add_file(key_file, SECRET)
        assert weights() == {"TabPFN weights": "WARN"}
        key_file.unlink()


@pytest.mark.parametrize("value, status", [("1", None), ("yes", None), ("", "WARN"), ("0", "WARN"), ("false", "WARN"),
                                           ("no", "WARN"), ("off", "WARN")])
def test_tabpfn_no_browser_is_read_as_the_tabpfn_package_reads_it(toy_machine, monkeypatch, value, status):
    monkeypatch.setenv("TABPFN_TOKEN", SECRET)
    monkeypatch.setenv("TABPFN_NO_BROWSER", value)
    assert weights().get("TABPFN_NO_BROWSER") == status


def test_other_model_versions(toy_machine, monkeypatch):
    monkeypatch.setenv("TABPFN_NO_BROWSER", "1")
    # Another 3.x version: its weights file has a name of its own, so a missing key gives only a warning.
    assert weights(model_version="v3") == {"TabPFN weights": "WARN"}
    monkeypatch.setenv("TABPFN_TOKEN", SECRET)
    assert weights(model_version="v3") == {"TabPFN weights": "PASS"}

    # A 2.x version needs a Hugging Face token, under one of three names. TabPFN's own key does not help.
    assert weights(model_version="v2.5") == {"TabPFN weights": "FAIL"}
    for name in ("HF_TOKEN", "HUGGINGFACE_HUB_TOKEN", "HUGGING_FACE_HUB_TOKEN"):
        monkeypatch.setenv(name, SECRET)
        assert weights(model_version="v2.5") == {"TabPFN weights": "PASS"}
        monkeypatch.delenv(name)

    # The variable TABPFN_MODEL_VERSION counts only when the config sets a blank.
    monkeypatch.setenv("TABPFN_MODEL_VERSION", "2.5")
    assert weights(model_version="") == {"TabPFN weights": "FAIL"}
    assert weights() == {"TabPFN weights": "WARN"}


def test_cfmd_profiles(toy_machine):
    config = {"input": {"source": "cfmd"}}
    assert preflight.cfmd_profiles_check(config).status == "WARN"
    default_folder = toy_machine.repo / "input" / "cfmd_cache" / "v1.3.2"
    add_file(default_folder / "manifest.rds")  # lists only what was downloaded so far
    assert preflight.cfmd_profiles_check(config).status == "WARN"
    for number in range(107):
        add_file(default_folder / f"Set{number}_taxonomic_profiles.tsv")
    assert preflight.cfmd_profiles_check(config).status == "PASS"
    config["input"]["cfmd"] = {"cache_dir": "~/cfmd", "ref": "my/branch", "datasets": ["One_2020"]}
    assert preflight.cfmd_profiles_check(config).status == "WARN"
    add_file(toy_machine.home / "cfmd" / "my_branch" / "One_2020_taxonomic_profiles.tsv")
    assert preflight.cfmd_profiles_check(config).status == "PASS"
    config["input"]["cfmd"]["cache_dir"] = ""
    assert preflight.cfmd_profiles_check(config).status == "FAIL"


@pytest.mark.skipif(os.geteuid() == 0, reason="the administrator may write everywhere")
def test_a_cfmd_folder_that_may_not_be_written_fails(toy_machine):
    folder = toy_machine.home / "cfmd" / "v1.3.2"
    add_file(folder / "One_2020_taxonomic_profiles.tsv")
    folder.chmod(0o555)
    check = preflight.cfmd_profiles_check({"input": {"cfmd": {"cache_dir": "~/cfmd", "datasets": ["One_2020"]}}})
    folder.chmod(0o755)
    assert check.status == "FAIL" and "you may not write to" in check.message


# ------------------------------------------------------------------ which checks a config gets

def names_of(checks):
    return {check.name for check in checks}


def test_a_config_gets_the_checks_it_needs(toy_machine):
    ranger = {"methods": {"pick": ["ranger"]}}
    assert names_of(preflight.database_checks(ranger)) == {"databases"}
    assert "GPU" not in names_of(preflight.workflow_checks(ranger, None))
    assert "input files" in names_of(preflight.workflow_checks(ranger, None))

    cfmd = ranger | {"input": {"source": "cfmd"}}
    assert names_of(preflight.database_checks(cfmd)) == {"cFMD profiles"}
    assert "input files" not in names_of(preflight.workflow_checks(cfmd, None))

    default = {"output": {"dir": "out"}}  # no methods.pick, so TabFlux trains TabPFN
    assert "TabPFN weights" in names_of(preflight.database_checks(default))
    assert "GPU" in names_of(preflight.workflow_checks(default, None))


def test_the_whole_script(toy_machine, tmp_path, config_dir, monkeypatch, capsys):
    """A config that is ready passes; the demo's two mistakes, an empty run date and a container path, are found; and
    a key that stands in a .Renviron file is not printed."""
    for name in ("quarto", "screen"):
        add_program(toy_machine, name)
    add_program(toy_machine, "Rscript", "Rscript (R) version 4.5.3 (2026-03-11)")
    monkeypatch.setenv("CONDA_PREFIX", str(toy_machine.programs.parent))
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    monkeypatch.chdir(toy_machine.repo)
    add_file(toy_machine.home / ".Renviron", f"TABPFN_TOKEN={SECRET}\nHF_TOKEN={SECRET}\n")
    data = tmp_path / "data"
    add_file(data / "combined.txt")
    add_file(data / "meta.csv")
    config_dir.mkdir()
    (config_dir / "machine.json").write_text(json.dumps({"protected_roots": [str(data)]}))

    ready = f"""
methods: {{pick: [ranger]}}
input: {{asv_path: "{data}/combined.txt", meta_path: "{data}/meta.csv"}}
output: {{dir: "{tmp_path}/results", run_date: 2027-01-31}}
"""
    config = add_file(toy_machine.repo / "runs" / "toy.yaml", ready)
    monkeypatch.setattr(preflight, "WARN_MEMORY_GB", 1)  # the test machine may have little memory
    assert preflight.main(["--config", str(config)]) == 0, capsys.readouterr().out
    assert preflight.main(["--config", str(config), "--databases-only"]) == 0
    capsys.readouterr()

    config.write_text(ready.replace("2027-01-31", '""').replace("pick: [ranger]", "pick: [ranger, tabpfn]"))
    assert preflight.main(["--config", str(config), "--json"]) == 2
    output = capsys.readouterr().out
    failed = {check["name"] for check in json.loads(output)["checks"] if check["status"] == "FAIL"}
    assert "output.run_date" in failed and SECRET not in output

    config.write_text("output: [not, closed\n")
    assert preflight.main(["--config", str(config)]) == 2
    output = capsys.readouterr().out
    assert "FAIL  run config" in output and "output.run_date" not in output
