---
name: check-setup
description: "Checks whether this machine is ready to run TabFlux: the programs, disk space, memory, TMPDIR, the input files, TabPFN's weights and key, the cFMD profiles and the run config, by running tools/preflight.py and explaining each failure and warning with its fix. Use it before any launch, when the user asks whether something is missing, or when a run failed for a reason that looks like setup."
allowed-tools: Bash(python tools/preflight.py *)
---

# check-setup

## When to use

- Before every launch. The `run` skill calls this first.
- When the user asks whether the machine is ready, or whether TabPFN's weights or the cFMD profiles are missing.
- When a run failed for a reason that looks like setup: a missing file or program, a full disk, memory, a missing key.

## Steps

1. Find the run config. If the user has not named one, ask which file. If there is none yet, use the `configure` skill first.
2. Run `python tools/preflight.py --config <config file>`. Add `--json` if you need to parse the result. If Python is not found, or says `No module named 'yaml'`, the conda environment `tabflux-r` is not active or too old. The user ends this session and types `conda activate tabflux-r`; for an old environment also `conda env update -n tabflux-r -f conda/tabflux-r.yml`. Then they start Claude Code again.
3. Read the report. Each check is PASS, WARN or FAIL, and WARN and FAIL come with a fix line. The exit code is 0 (all pass), 1 (warnings) or 2 (failures).
4. For every FAIL and WARN, tell the user in plain words what it means, why it matters for TabFlux and the fix. `references/checks.md` explains each check. Do not list the PASS lines.
5. If the `protected roots` WARN says that the guard protects no folder, or an `input folder` has a WARN, the guard does not keep those folders read-only yet:
   1. Show the user the folders that hold the input tables, from the run config and the report. Never guess a path. Leave out a path that the report says does not exist: correct that key in the run config, or connect the disk it is on, and run the preflight again. A config with cFMD input names no input tables, so it adds no folder.
   2. After the user's yes, add them in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.add_protected_roots(['<folder>', '<folder>'], repo='.'))"`
   3. Never edit or replace `machine.json` yourself.
6. If the report says that a protected root is or contains the repository, or does not exist, show the user that entry. One that does not exist may lie on a disk that is not connected: remove it only when the user says that the path is wrong or the folder is gone for good. After their yes, remove it in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.remove_protected_roots(['<folder>']))"`
   If the report names an entry that the guard cannot use, such as a relative path, ask the user which folder is meant: they write its full path into `machine.json`, as the report says.
7. Folder for temporary files. Show the user, read-only, `tmpdir` from `machine.json`, and ask which folder runs should use when none is recorded and `/tmp` is small. After the user's yes, record it in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.set_machine_facts({'tmpdir': '<folder>'}))"`. Never guess a folder. `launch.py` gives the recorded folder to the run and checks it in its dry run; the preflight on its own goes on checking the shell's `TMPDIR` or `/tmp`. TabFlux uses neither of the other two folders that `machine.json` can hold, `conda_prefix` and `downloads_dir`: leave them as they are.
8. If `TabPFN weights` or `cFMD profiles` has a FAIL or WARN, offer the `get-databases` skill.
9. After the user fixes something, run the preflight again and report the new result.
10. Say what the preflight does not test: the other settings of the config, whether the tables fit together, and the R packages. The check of the config does (`configure` skill, step 8), and it comes before every run of a new or changed config.

## Confirm with the user

- Nothing for the checks themselves: they only read.
- Adding or removing folders in `protected_roots`, and recording `tmpdir`: show the folders and ask first.

## Never

- Never fix a failure yourself by deleting, moving or editing a download, an input or an output.
- Never install or update anything. Give the user the command.
- Never open an .Renviron file, not with cat, grep or a script; tools/preflight.py says which names are set, never their values.
- Never print the value of a key or token. Report whether it is present.
- Never say the machine is ready while a FAIL stands. A WARN needs the user's decision.
- Never write `machine.json` by hand or replace it. You change it only through `add_protected_roots`, `remove_protected_roots` and `set_machine_facts`, which keep every other key. Where the report asks for a repair, the user makes it.

## References

- `.claude/skills/check-setup/references/checks.md`: each check, when it warns or fails, and the fix.
- `tools/preflight.py` and `tools/preflight_lib.py`: the checks themselves.
- `machine.json`, in the user's BioFlux config folder (`$BIOFLUX_CONFIG_DIR`, default `~/.config/bioflux`). Two of its keys matter here:
  - `protected_roots`: the input folders the guard keeps read-only;
  - `tmpdir`: the TMPDIR for runs.
