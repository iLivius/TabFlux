---
name: configure
description: "Writes a TabFlux run config through a short interview: infers what the input files reveal, asks only what it cannot infer, writes a new config from the template with its comments kept, and tests it with the workflow's check, which trains no model. Use it when the user wants to set up a new run or change settings."
allowed-tools: Bash(python tools/status.py *)
---

# configure

## When to use

- The user wants to set up a new run.
- The user wants to change settings of an existing config.

## Steps

1. Find the template. It is `config.yaml` in this repository. For a run on cFMD data, or to repeat a demo, it is the demo config that fits: `config_cfmd_demo.yaml`, `config_cfmd_category.yaml` or `config_metaflux_demo.yaml`. The config of a new run is always made from one of these. Never write one from scratch.

   **For a resume (a stopped or failed run is to go on with a changed setting), never start from the template: the run's own settings would be lost without a word. These points then replace what the steps say:**
   - Only `execution.num_threads`, `execution.num_jobs` and `execution.future_globals_max_gb` may change, and what a stop message says to put back. `output.dir`, `output.run_date`, `dataset.id`, `dataset.version` and `dataset.target` stay as they are: they make up the path of the run folder, through which TabFlux finds what it has saved. Any other change is a new run, with a new `dataset.version` and a new `output.dir`: then use the steps below as they are written.
   - Start from the config that the run's last attempt ran with. Run `python tools/status.py --output-dir <output folder> --json`: `record` is the newest run record, and n is the number of entries in `attempts`. The config is `config-attempt-<n>.yaml` in that record, the copy of the last attempt, else `config.yaml`. A copy with a higher number is from a start that failed: do not use it. If `record` is null, or is another run's than the one that is to go on, ask the user for the config that run was started with.
   - Exception: after a stop that says the saved results were made with other settings (steps 03, 09, 13 and 14), the copy of the last attempt holds the wrong settings. Take the newest copy from before the change: that of an earlier attempt or, when the change came with a new run name, that of the older run record. Show the user every key in which the two copies differ, because the stop message names only the settings that TabFlux records.
   - Steps 2 and 3: skip the interview, ask only about the change.
   - Step 5: show the old and the new value of each changed key.
   - Step 6: the new file is a copy of the run's config.
   - Step 10: the `run` skill then resumes the run (`--resume`) with the new file and the run's old name. If the user had to give you the config, it is not a resume: the `run` skill starts it with the new file under a new name, with the same output folder. Never use `--resume` there: it finds no run, or goes on with the other one. A run whose `output.dir` is empty cannot go on like this: see the `run` skill, step 8.

2. Find the input tables and what goes into which key. List the input folder, file names only.
   - A count table with a taxonomy table goes into `input.counts_path` and `input.taxa_path`. One combined table, such as MetaFlux's `asv_table_seqs.txt`, goes into `input.asv_path`. The metadata goes into `input.meta_path`.
   - Set the keys of the other layout to `""`: the template holds placeholder paths, and TabFlux stops when both layouts are set.
   - With cFMD data set `input.source: "cfmd"`, and set the unused `input` paths to `""`.
   - Of the metadata, read only the header line: `gzip -cdf <metadata file> | head -n 1` (it also reads a file that is not compressed). Propose from it which column holds the classes and which one says where a sample comes from. Print nothing of the count table: its first line holds the sample names.
3. Ask the user only what you cannot infer. Ask few questions at a time, and state your inference so the user can correct it.
   - Read only the header line of the metadata and, for the columns the user names, the counts per value. Ask in this order: which column holds the classes (dataset.target); whether samples come from several studies, sites, fields, batches or repeated subjects (dataset.group; if none, set group to "" and evaluation.outer to cv, and say that the score is too good if this is wrong); which class is positive when there are two; which levels; which learners (tabpfn needs a GPU, a licence and an 876 MB download; [ranger] is the cheap first run). Leave seed, nested, prior_correction and smote alone unless the user asks.
   - Samples per class, for the column the user named:

     ```bash
     Rscript -e 'm <- data.table::fread("<metadata file>", na.strings = c("", "NA")); print(table(m[["<class column>"]], useNA = "ifany"))'
     ```

   - Groups and the classes in them, before you propose `evaluation.outer`. It prints counts and class names, no group names, which can be the names of subjects:

     ```bash
     Rscript -e 'm <- data.table::fread("<metadata file>", na.strings = c("", "NA")); n <- table(m[["<group column>"]], m[["<class column>"]]); cat("groups:", nrow(n), "\nwith every class:", sum(rowSums(n > 0) == ncol(n)), "\nwith one class:", sum(rowSums(n > 0) == 1), "\nsamples without a group:", sum(is.na(m[["<group column>"]])), "\nsamples per group, smallest and largest:", range(rowSums(n)), "\ngroups that hold each class:\n"); print(colSums(n > 0))'
     ```

   - `references/questions.md` says what to propose for each answer, `evaluation.outer` included.
4. Leave the settings alone that `references/questions.md` lists as not to be touched.
5. Show the user the planned values for the config: each changed key and its value. For a new run these are always among them, also where the template leaves a key empty:
   - `output.dir`: a new folder of its own for this run, never empty, never this repository or a folder above it, and never `runs/`. The run record will lie in it, and the guard blocks every edit in a folder that holds one. Outside the repository, or in a folder that git ignores, such as `out/<run name>`. An empty value is the repository, and the preflight refuses it.
   - `output.run_date`: today's date, in quotes.
   - `dataset.version`: a label for this run, in quotes.
   - `execution.num_threads`: a number, after asking. `auto` takes every core of the machine.
   - `importance.levels`: the chosen levels, or `[]` for all. `config.yaml` names family and genus only, so another level would get no importance analysis.
   - `dataset.target`, `dataset.group` and `evaluation.outer`: the values in `config.yaml` are placeholders.
   - with cFMD data, `input.cfmd.cache_dir`: outside `output.dir`, so that the next run finds the download. The demo configs name `/work/out/cfmd_cache`, which exists only in the container.
6. After the user agrees, write a new config file in `runs/` (make the folder if it is missing; git ignores it): a copy of the template with every comment kept, and only the agreed keys changed. Never overwrite an existing config. Pick a new file name.
   - Write every on/off setting as `true` or `false`, never as `y` or `n`: TabFlux takes these for true and false, but `tools/status.py` and `tools/launch.py` read them as text.
   - Put text in quotes: `dataset.version: "1.10"` without quotes would be the number 1.1.
7. Check that no run is going in the output folder: `python tools/status.py --output-dir <output folder of the new config> --json`, with the folder as an absolute path (a relative one in the config starts at the repository).
   - Stop and tell the user if `state` is `running`, or if `cannot_see` names a lock folder (`*_saved_learners.lock`), whatever the `state`: a run may be going or was killed. Make no check then.
   - If the command says that the folder `is not a folder` and exits 2, the folder does not exist yet and no run is going there: go on to step 8, and do not create the folder. For a resume it means that the config names the wrong folder: correct it first.
   - Never use `--launch-dir`: it sees nothing here.
8. Run the check, from the repository: `Rscript scripts/run_multi_tax_levels.R --check <new config>`
   - It runs steps 01 to 10 of every level on the real tables, all that comes before the first model. It writes into a temporary folder, which it removes, and installs nothing. `output.dir` and earlier results stay as they are.
   - With input.source: cfmd this downloads the profiles: ask first. They go into `input.cfmd.cache_dir` (5 to 14 MB), where the run finds them.
   - It can outlast the time limit of your shell tool: run it in the background. It has passed only when it prints `Check passed` and exits 0.
   - The same command without `--check` is the real run. Never type it from this skill.
9. Report the check: whether it passed, and every note, warning and error it printed, in plain words. `docs/troubleshooting.md` explains each message. Fix the config if the user agrees, and run the same check again, never the command without `--check`. If it names missing R packages, stop: the user runs `Rscript conda/install_r_packages.R` in `tabflux-r`.
10. Next, suggest the `check-setup` skill, then `run`.

## Confirm with the user

- Writing the config file: show the keys and values first, then the file name.
- Any later change to the config: the same.
- The check of a config with cFMD data, because it downloads.

## Never

- Never overwrite an existing config. Never edit a template.
- Never write a secret into the config.
- Never print rows of a table, sample names or sequences.
- Never run scripts/run_multi_tax_levels.R without --check yourself; a real run starts only through tools/launch.py.

## References

- `config.yaml`: its comments explain every key. The same as tables: `docs/reference/configuration.md`.
- `.claude/skills/configure/references/questions.md`: the interview, what to propose, and the settings to leave alone.
- `docs/getting-started/your-data.md`: the layout of the tables, and what TabFlux checks in them.
