---
name: monitor
description: "Reports where a TabFlux run stands: the step and taxonomic level under way, the stages done, a deliberate stop with its reason and the way on, or a failure with its log and likely cause, through tools/status.py. Use it whenever the user asks how a run is going, why it stopped, or how to resume."
allowed-tools: Bash(python tools/status.py *)
---

# monitor

## When to use

- The user asks how a run is going, whether it is finished, why it stopped or how to resume.
- After the `run` skill has started a run.

## Steps

1. Find the run record folder: the path `launch.py` printed, or the newest folder in `<output folder>/bioflux/runs/`. For a run not started with `launch.py`, use `--output-dir <output folder>` instead of `--record`. It reads the newest run record in that folder if there is one, so compare `record` in the answer with the run the user means. Without a record it reads only the stage files, the lock folders and `logs/run_outcome.tsv`: it can say how a run ended, but not whether one is going. Never use `--launch-dir`: it sees nothing here.
2. Run `python tools/status.py --record <record> --json`. For a routine check, hand the record to the `run-watcher` subagent instead and use its short report.
3. Read `state`: `running`, `finished`, `stopped`, `failed`, `interrupted` or `unknown`.
   - Report it with the step and level under way (`current`) and the stages finished, naming the last finished stage. There is no count of steps done.
   - A run goes through the taxonomic levels one after another. Until it is finished, the stages are those of the level under way, so they begin again with each level; their evidence names the level. The levels and their order stand in `dataset.tax_level` of the record's `config.yaml`: name the ones still to come.
   - Steps 13 and 19 print their lines late, in bursts. A console that stands still there is no sign of a hang.
   - Stages that do not apply to this run's config (`when` in `tools/monitor.yaml`) are not listed. A level that `importance.levels` leaves out has no importance analysis, even when that stage shows done. A blank `preprocessing.selecting` or `importance.method` hides its stage, although TabFlux's default then applies.
   - A run is finished when `state` says so; its row in `logs/run_outcome.tsv` then says `success`.
4. If there is a `problem`, read its `kind`. Its `rule` is a step, such as `13_train_models`:
   - `deliberate_stop`: TabFlux stopped on purpose. Give the `reason` and the `next_step`.
   - `stopped_by_signal`: the run was told to stop (Ctrl-C, or a kill signal). `rule` is the step it was in, when that is known, and nothing is known to be wrong with that step. Ask the user whether the stop was intended before suggesting anything.
   - `interrupted`: the screen session is gone and no exit was recorded, so why the run ended is not known. Give the `reason` and the `next_step`: a step may still be computing.
   - `not_started`: `launch.py` could not start the run, so nothing was computed and there is no log to read. Give the `reason` and the `next_step`.
   - `known_failure`: a known message. Give the `rule`, the `reason`, the `next_step` and the log file to read.
   - `failure`: unknown cause. Give the `rule`, the `reason`, the `next_step` and the log file. Read the end of that log, and say only what it shows. Then search `docs/troubleshooting.md` for the first words of the message.

   The log of a failed step is `<run folder>/report_parts/<step>/output.txt`: what the step printed, its warnings and the error. A step that failed before the run folder existed (steps 01 to 03) is on the console only: read the end of the record's `console.log`.

   State `interrupted` with a `known_failure` or a `failure`: that step had failed before the run was stopped or broke off. Its cause must be settled before a resume, also when the stop was intended.
5. Report `degraded` and `cannot_see` in one line each. A run not started with `launch.py` cannot be seen in full. Ask for the console text if the user kept it. If `cannot_see` says that another run may be going in the output folder, `state` is only the recorded run's: say both, and ask the user which run they mean before you call anything finished. How to read such entries:
   - An entry that begins with "whether another run is going in this output folder", or that names a lock folder, is a sign of another run. The entry "whether a run is going (no process is looked for without a run record)" is no sign: every answer without a run record has it.
   - Before you speak of removing a lock folder, read its `info.txt`, which names the config, the start time, the process and the machine. Before you say that a lock is left over, run `pgrep -af '[r]un_multi_tax_levels.R|[t]abflux_run_level.R'` on the machine that `info.txt` names (if it names none, on the `host` in the run record's launch.json), and ask the user whether a container, another server or another person uses this output folder. If any of this is unknown, or there is no run record, treat the lock as live. Only the user removes it, once they are sure.
   - An entry that begins with "the screen session (the run was started" names another host or another user: the screen session cannot be seen from here, so `state` is `unknown`. Name the host or the user, and ask the user to check there. Until that is settled, do not say that the run is over, and offer neither a resume nor a new start in that output folder: `launch.py` refuses both.
   - The entry "screen sessions (screen -ls gave no answer; try again)": whether the run is going is not known at the moment. Ask again in a minute, and offer nothing until there is an answer.
   - An entry that begins with "launch.json of the run record": the file that names the run's screen session is missing or damaged, so `state` can be `unknown` while the run is going. Have the user look with `screen -ls` on the machine of that run.
   - An entry that begins with "which run wrote the outcome table's last row" says that another run probably ended in this output folder. Tell the user its outcome and time, and that the files there may be that run's. Ask which run they mean before you offer a resume or a summary. If the last of `attempts` has no `exit`, look also at `host` in the record's `launch.json`, and ask the user whether they started that run themselves: a run of another host or user gets no entry of its own here. For such a run the point on the screen session above holds, whatever the `state`.
6. Offer a resume only when the cause of a failure is clear and fixed. After `stopped_by_signal`, or state `interrupted` without a failed step, you may offer it once the user has confirmed that nothing of that run is still going. A resume goes through the `run` skill: `launch.py --resume`, after the user agrees. A config change for a resume goes through `configure`, which then starts from the run's own config, after the user agrees. `references/stops.md` says for each message whether the same run can go on or a new one is needed.
7. If the state is `finished`, say so. Offer the `summarize` skill only when no other run may be going in the output folder (step 5).

## Confirm with the user

- Any resume it proposes, and any config change.

## Never

- Never start, stop, resume or kill a run from this skill.
- Never guess a cause the status output and the logs do not show. Say "the cause is not known yet".
- Never edit or delete a log, a record, a lock folder or an output.
- Never call a run finished because the console went quiet. Use `state`.
- Never pass on sample names that a log shows. Say how many samples it is about.

## References

- `tools/status.py`: the options are in its header. `tools/monitor.yaml`: the stages, stops and known failures.
- `.claude/skills/monitor/references/stops.md`: the stages, the deliberate stops and the known failures in detail.
- `docs/troubleshooting.md`: every message of TabFlux, with its cause and its fix.
