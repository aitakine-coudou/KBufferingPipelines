# Codex — bounded follow-up after takeover approval

Use ONLY after the author has reviewed `handover/PIPELINE2_COMPLETION_PLAN.md` and explicitly selected a task.

Read `AGENTS.md`, the specific relevant portions of the five takeover documents, and the exact code/data/report files required for this task. Do not reread the whole repo or original chat history by default.

The author-approved single task is: **[INSERT EXACT TASK AFTER TAKEOVER]**.

Before editing or running scientific code, present:
- task objective and licensed scientific claim/output;
- exact input files, calibration branch, animal-level units and code path;
- proposed files to change/create;
- known tests, expected result schema, run identity and output directory;
- execution/compute scope and stop conditions;
- any missing facts marked `[TO VERIFY]` rather than guessed.

Do not proceed with implementation until the author's instruction authorizes it. Once authorized, make small uncommitted changes on `pipeline2-finalization`, run the smallest valid tests/pilot, preserve prior outputs, provide source/result provenance, show `git diff` and candidate figures/tables, then stop for approval before committing.
