---
name: run
description: "Launches a TabFlux run the safe way: checks first, shows the exact command, cores and expected duration, and after the user agrees starts it in a detached screen session with the console captured and a run record written, through tools/launch.py. Use it whenever the user asks to start, restart or resume a run, or how to stop one."
---

# run

## When to use

- The user asks to start, restart or resume a run.
- The user asks how to stop a run.

## Steps

1. Run the `check-setup` skill first, with the run config. Do not go on while a FAIL stands. For a WARN, tell the user and let them decide. Then make sure of the check of the config: `Rscript scripts/run_multi_tax_levels.R --check <config>` must have passed on this exact config on this machine. If not, run it first (ask before that when input.source is cfmd, because it downloads). If it names missing packages, stop: the user runs `Rscript conda/install_r_packages.R` in tabflux-r. A real run would install them without asking.
2. Pick a short run name with the user (letters, digits, `_` and `-`). There is no core count to choose here: the run takes the cores that `execution.num_threads` in the config allows. Another number goes into the config, through the `configure` skill.
3. Show the plan without starting anything:
   `python tools/launch.py --config <config file> --name <name> --dry-run`
   Add neither `--cores` nor anything after `--`: `launch.py` refuses both for TabFlux. A changed setting goes into the run config, through the `configure` skill.
4. Read the exit code of the dry run.
   - Exit 2 means refused: tell the user the reason from the output, and do not work around it. Where the reason gives a command that ends the record of a run that is over, do not run it yourself: the user runs it in a terminal, once they have made sure that the run is over. A lock folder: see below.
   - Exit 1 means the checks gave warnings and the warnings are not accepted yet: the plan is shown all the same, unless something else is in the way too, which the output then names after the warnings (a run that is going, a lock). Tell the user the warnings and let them decide. What else is in the way must be settled first: `--accept-warnings` does not get past it.
   - A warning named `output folder` or `resume` says that settings differ from those of the earlier run, or that the earlier run had finished. Show the user its text and the old and the new value of each setting it names (the warning says where the old config is). Of a token or password say only that it changed.
5. Show the user the exact command from the output, the cores (`execution.num_threads`; `auto` is every core), the memory and the expected duration. Say where the run record will be. If step 13 will download the TabPFN weights (876 MB, `check-setup` warns of it), say that too.
   - Durations on a workstation with a GPU and 32 threads: the amplicon demo (144 samples, one level, `tabpfn` and `ranger`) 31 min, or 2 h 13 min without feature selection, or 17 min with `ranger` alone on 16 threads; the cFMD demo (891 samples, one level) 7 min. A run grows with samples, taxa, learners and folds, and each level is a full run of its own. The first steps of a level take as long as they took in the check.
   - Memory grows with the number of parallel workers, and step 19 can start one per thread: on 16 threads the cFMD demo held up to 11.3 GB (`docs/cfmd/running.md`), and the amplicon demo with `ranger` alone up to 11.7 GB. If the machine has less to spare, say so before the launch: a lower `execution.num_threads` goes into the config through the `configure` skill.
6. Wait for the user's yes. A yes to the dry run is not a yes to the launch.
7. Start the run: the same command without `--dry-run`. If the dry run exited 1 because of warnings and the user accepted them, add `--accept-warnings`.
8. A resume of a stopped or failed run uses the same command with `--resume`. It continues the newest run record and copies the failed logs first. `--name` stays the run's old name. Show the plan with `--dry-run --resume` and ask first.
   - A resume repeats every step and reuses finished tunings, models and folds ("What a rerun reuses", `docs/reference/output.md`). A tuning that was cut off starts again.
   - Resume only with an unchanged config. Exceptions: execution.num_threads, execution.num_jobs and execution.future_globals_max_gb after a memory or size stop, and a setting that a stop message says to put back. Any other change is a new experiment: a new dataset.version and a new output.dir, started without --resume. TabFlux itself does not notice many of these changes and would report old results, so the warning of `launch.py` about other settings counts.
   - Another num_threads or num_jobs can also move the scores a little, so learners tuned before and after the stop are not computed alike: tell the user, and offer a new run for results to publish.
   - With a changed setting, `--config` takes the new config file that `configure` wrote for this resume.
   - A run that `launch.py` did not start cannot be resumed this way: it goes on as a new launch under a new name, with the config it was started with and the same output folder. If its `output.dir` is empty, that folder is this repository, which `launch.py` refuses, and with another folder the run would start from zero. The user then goes on in a terminal, as they began: `Rscript scripts/run_multi_tax_levels.R <config>`, with `output.run_date` set to the date at the start of the run folder's name.
   - `launch.py` refuses a resume and a new start alike while the newest run record in the output folder is from another user or another machine and has no recorded end: its message says what to do.
9. A restart is either `--resume` (continue the newest run record) or a new launch under a new name. Ask the user which one, show the plan with `--dry-run`, and start it only after the user agrees. Never restart by deleting outputs. A new run name alone does not start from scratch: with the same output.dir, run_date, dataset.id and dataset.version TabFlux goes on in the old run folder and reuses its results. To start from scratch, configure first writes a config with a new dataset.version and a new output.dir.
10. Give the user what the command printed: the run record folder, the screen session and how to attach to it (`screen -r <session>`). Detach with Ctrl-A then D; closing the terminal only detaches it too. Say that the session stays empty for the whole run: all output goes into the run record, so an empty screen does not mean that the run hangs. To follow the run, the user types `tail -f <record>/console.log` in a terminal (Ctrl-C there ends only `tail`), or asks you.
    - To stop the run, the user attaches with `screen -r <session>` (in a later session, the name is `screen_session` in the run record's launch.json; it changes with each resume), presses Ctrl-C once and waits, still without any output, until the session closes by itself; finished tunings and folds are kept. Never use `kill` or `screen -X quit`: they can leave the lock folder behind. So does a closed terminal when the run was started in it by hand.
11. Check how it began: `python tools/status.py --record <record>`. Later checks belong to the `monitor` skill. Steps 13 and 19 print their lines late, in bursts, so `console.log` can stand still for a long time while they compute. That is no sign of a hang: `current` in `tools/status.py` names the step.

## A lock folder

While a run is going, the output folder holds one folder `<run folder>.lock` per level. Its `info.txt` names the config, the start time, the process and the machine (`host`; for a run in a container, the container's ID, which `docker ps` lists). TabFlux removes the folders itself when the run ends, also after an error or Ctrl-C. `launch.py` refuses to start while one is there.

Before you say that a lock is left over, run `pgrep -af '[r]un_multi_tax_levels.R|[t]abflux_run_level.R'` on the machine that its `info.txt` names (if it names none, on the `host` in the run record's launch.json), and ask the user whether a container, another server or another person uses this output folder. If any of this is unknown, or there is no run record, treat the lock as live. Only the user removes it, once they are sure.

## Confirm with the user

- The launch: the exact command, the cores, the memory and the expected duration.
- A resume, after the user has seen the reason the run stopped.
- `--summarize-at-end`, only when the user asks for it.

## Never

- Never start a run without the user's yes to the exact command.
- Never run scripts/run_multi_tax_levels.R without --check yourself; a real run starts only through tools/launch.py.
- Never start a second run on the same output folder.
- Never stop a run yourself: no `kill`, no `screen -X quit`, no keys sent to the session. Give the user the steps.
- Never delete the run record, a lock folder or any output to make a launch pass. Never run a clean-up script. A lock folder counts as held until the user has made sure, on the machine of that run, that none of its processes is left, and only the user removes it.
- Never change the workflow's code to get past a refusal.

## References

- `tools/launch.py`: the options are in its header.
- `docs/reference/output.md`, What a rerun reuses: what a resume takes over, and what stops it.
- `.claude/skills/monitor/SKILL.md`: what to do after the start.
