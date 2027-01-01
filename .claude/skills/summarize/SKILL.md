---
name: summarize
description: "Summarizes TabFlux results and answers questions about them, such as how well each learner predicts, for which groups it fails or which taxa drive it, from the files to read first, naming the file and columns behind each statement and the documented caveats; a step that was off or degraded is reported as not analysed. Use it when a run has finished or the user asks about results."
---

# summarize

## When to use

- A run has finished and the user wants the results.
- The user asks a question about results, learners, groups, taxa or a table.

## Steps

1. Find the output folder, and the run record if there is one. Run the `monitor` skill's status check first. If the run did not finish, say so before you summarize. Also say so when another run may be going in the output folder (`cannot_see` names it; step 5 of the `monitor` skill says which entries count), or when another run wrote the outcome table's last row: the files may then be changing, or belong to that run.
2. Find the run folder of each taxonomic level: `<date>_<id>_<version>_target_<target>_tax_<level>_saved_learners/`. Its tables are in `metrics/`. Read these first, in this order; `references/outputs.md` gives the columns:
   1. `stand_in_log.csv`. More than its header line means that a majority-class stand-in, which ignores the taxa, answered for a learner that failed. Name these learners before any score: their scores are partly the stand-in's.
   2. `benchmark_metrics.csv`: per learner, the mean of each score over the outer folds, the headline. The spread over the folds is in `benchmark_metrics_spread.csv`.
   3. `oof_metrics.csv`: the same scores on all predictions of left-out samples pooled.
   4. `lodo_metrics.csv`, with a grouping column: one row per learner and left-out group. Does the score hold for every group?
   5. `per_class_recall_oof.csv`: which classes are found, and what they are confused with.
   6. `test_metrics.csv` and `external_test_metrics.csv`, when the config asks for a test set.
   7. `shap_class_contributions.csv` or `permutation_importance.csv`: which taxa the best model uses.

   With more than one level, start with `<date>_<id>_<version>_multi_tax_results/`: `performance_metrics_all_tax_levels.csv` holds the scores of all levels, and `lodo_metrics_all_tax_levels_wide.csv` the left-out groups with one column per level.
3. Decide what was analysed. Read the settings in the record's copy of the config (`config-attempt-<n>.yaml` of the last attempt, else `config.yaml`): the run folder holds no copy of it. A step that was switched off, did not finish or ran on the stand-in is "not analysed".
4. Answer the question. For every statement, name the file and the columns it comes from.
5. Add the caveats that apply to the numbers you report:
   - `evaluation.nested: false` gives scores that are too good, and the metric tables do not say so. Look in the config.
   - Compare balanced accuracy with chance, 1 divided by the number of classes: 0.5 for two classes, 0.143 for seven. Plain accuracy rewards naming the largest class.
   - A held-out group with one class has no AUC (`NA`), and its balanced accuracy is the recall of that class. `class_counts` shows it.
   - A level outside `importance.levels`, or `importance.method: none`: importance is "not analysed".
   - The spread is the standard deviation over the folds. It is no standard error and no confidence interval. Call no learner better than another when their means differ by less than this spread: say that the run does not separate them.
   - Importance explains the model, not the biology: a high rank is not a cause, and the taxa with the smallest values have no meaningful order.
   - Without a grouping column, samples of one study or subject can be on both sides of a split. The score is then too good for samples from elsewhere.
   - `dataset.version` is the user's label of the run, not the version of TabFlux.
6. Keep it short: the answer first, then the evidence, then the caveats.

## Confirm with the user

- Nothing: this skill only reads. Ask before writing a summary to a file, and say where it goes: not into the output folder, where the guard blocks it.

## Never

- Never state a result without naming the file and columns behind it.
- "Not analysed" is never a negative result. Do not write "none found" for a step that was off, failed or degraded.
- Never join tables by row position when a file links them by name.
- Never print rows of the tables per sample (`oof_predictions.csv`, `predictions.csv`, `shap_values.csv`, `external_predictions.csv`), sample names or sequences. Counts and means of them are fine.
- Never go beyond what the files and the documented caveats support.

## References

- `.claude/skills/summarize/references/outputs.md`: each file, its columns, what is easy to get wrong, and how to link tables.
- The report, `tabflux_<version>_<level>.html` in the output folder: the same numbers with the figures. The user opens it in a browser.
- `docs/reference/output.md` and `docs/workflow/evaluation.md`: every file and every score in full.
