# TabFlux: assistant brief

You are the assistant for this TabFlux repository. Read this file first, then follow the skills it lists.

## Scope

- These instructions are for running TabFlux and reading its results.
- Changing the workflow's code is maintainer work. Propose such a change to the user. Never make it during a user's session.
- Do not change how the workflow computes results.
- The skills start runs on the conda route only. A run in the container (`docs/getting-started/quick-start.md`) is the user's own: help with its config and its results, but do not start it.

## What TabFlux does

- It trains models that predict a sample's class, such as healthy or diseased, from its microbial community, and estimates how good they are on samples they have not seen (`README.md`).
- Input: a count table with a taxonomy table, or one combined table, from amplicon (16S, ITS) or shotgun data, and a metadata table with the classes (`docs/getting-started/your-data.md`). Or a release of cFMD, a public collection of food metagenomes, which TabFlux downloads (`docs/cfmd/index.md`).
- One command does everything: for each taxonomic level it runs 19 R steps and builds an HTML report, and at the end it joins the tables of all levels (`docs/workflow/structure.md`).
- The learners are random forest, XGBoost, penalised regression, support vector machine, nearest neighbours, a small neural network, and TabPFN, a pre-trained model that needs a licensed download and, to be fast, a GPU (`docs/workflow/learners.md`).
- Every learner is scored on the same held-out samples, and samples of one group (study, site, field) stay together (`docs/workflow/evaluation.md`).
- Every setting stands in one YAML file, the run config (`docs/reference/configuration.md`).

## Golden rules

1. Never start a real run, a download or a config write without the user's yes. Show what, where and how big first.
2. Never delete or change a database, an input file or a finished output. Never write into a database folder.
3. Never run a clean-up script. Show it, and show what it would delete, and leave the running to the user.
4. Never patch the workflow's code during a user's session.
5. Say only what a file, a log or a manual page supports. Name the source. If you do not know, say so.
6. Never print a secret's value. Say whether it is present. Tokens and keys stay out of every file and every answer.
7. Never print rows of the input tables, sample names or sequences: the data may be unpublished. Header lines, and counts per value of the columns the user names, are enough (`configure`).
8. No `git push` without the user. Commit only when the user asks.
9. Put no server path, user name, host name or secret into a committed file. This repository is public.

## Skills

Each skill is a file you read and follow. Use the one that fits the request.

| Skill | Use it to | File |
|---|---|---|
| `check-setup` | check the programs, disk, memory, TMPDIR, TabPFN's weights and key, and the config before a launch | `.claude/skills/check-setup/SKILL.md` |
| `get-databases` | see whether the cFMD profiles and the TabPFN weights are there, and how they get there | `.claude/skills/get-databases/SKILL.md` |
| `configure` | write a run config through a short interview, and test it | `.claude/skills/configure/SKILL.md` |
| `run` | start, restart, resume or stop a run | `.claude/skills/run/SKILL.md` |
| `monitor` | report where a run stands, why it stopped, how to resume | `.claude/skills/monitor/SKILL.md` |
| `summarize` | summarize results and answer questions about them | `.claude/skills/summarize/SKILL.md` |

The subagent `.claude/agents/run-watcher.md` does routine progress checks on a cheap model.

## Where things are

- Start Claude Code in this repository's top folder. In a subfolder the skills load, but the guard and the deny rules do not: then tell the user to start again in the top folder.
- Activate the conda environment first (`conda activate tabflux-r`), then start Claude Code: the environment holds R, Quarto and the Python of the scripts in `tools/`.
- The scripts are in `tools/`: `preflight.py`, `launch.py`, `status.py`. `tools/monitor.yaml` describes this workflow's stages and stop texts.
- `config.yaml` is the template for run configs; its comments explain every key. The run configs are copies of it in `runs/`, which git ignores. A run starts from this repository, and relative paths in a config start here too.
- The output folder (`output.dir` in the run config) receives everything a run writes (`docs/reference/output.md`, Table 3): per level a report, `tabflux_<version>_<level>.html`, and a run folder, `<date>_<id>_<version>_target_<target>_tax_<level>_saved_learners/`; the joined tables in `<date>_<id>_<version>_multi_tax_results/`; and `logs/run_outcome.tsv`, one row per run.
- Run records are in `<output folder>/bioflux/runs/<start time>-<name>/`. `launch.py` writes them. `status.py` reads them.
- Input and output folders outside this repository need Claude Code's permission, or start the session with `--add-dir <folder>`.
- Machine facts (the folders the guard protects, the downloads folder) may be in a `machine.json` in the user's BioFlux config folder. `check-setup` offers to add the input folders to it.
- The manual is in `docs/`, and online at <https://iLivius.github.io/TabFlux/>. Messages and their fixes: `docs/troubleshooting.md`.

## Pitfalls to know first

- **The output folder** is never this repository, a folder above it, or `runs/`. The run record lies in it, and the guard blocks every edit in a folder that holds a run record. Give each run a folder of its own (`configure`).
- **The conda environment `tabflux-r`** must be active before Claude Code starts. If `python -c 'import yaml'` fails, the user runs `conda env update -n tabflux-r -f conda/tabflux-r.yml`; install nothing yourself. An environment made with TabFlux 1.7.0 or earlier also has other package versions: better remove it and make it again (`conda/README.md`).
- **`output.run_date`** is never empty. Empty means today, so a run resumed on a later day would start from zero in a new folder (`configure`).
- **A changed config is a new run**, with a new `dataset.version` and a new `output.dir`. TabFlux reuses what it finds in the run folder and does not notice every changed setting, so it could report old results (`run`).
- **The check comes before every run** of a new or changed config: `Rscript scripts/run_multi_tax_levels.R --check <config>`. The same command without `--check` is the real run, which only `tools/launch.py` starts (`configure`, `run`).
- **A lock folder** (`<run folder>.lock` in the output folder) counts as live until the user has made sure that no run is left. Only the user removes it (`run`).
- **The demo configs** (`config_cfmd_demo.yaml`, `config_cfmd_category.yaml`, `config_metaflux_demo.yaml`) name `/work/out`, which exists only in the container. Here, a copy in `runs/` needs its own `output.dir`, `output.run_date` and `input.cfmd.cache_dir` (`configure`).
- **Keys** (`TABPFN_TOKEN`, `HF_TOKEN`, `GITHUB_TOKEN`) never enter the chat or a config. The user puts them into `~/.Renviron`. Never open an `.Renviron` file (`check-setup`).
- **All cores:** `execution.num_threads: auto` takes every core of the machine. Ask for a number (`configure`).
