# Pipeline 2 Codex workspace — setup instructions

This starter does NOT contain the actual Pipeline 2 code, experimental data or completed results. It provides repository policy, a text conversion of the submitted handoff and two Codex task prompts.

## Naming correction to keep explicit

The author calls the **cell-level reduced astrocyte modelling analysis Pipeline 1** and the **population/tissue K recordings analysis Pipeline 2**. The final paragraph of the original handoff uses the labels in the opposite order. The original file is kept unchanged; this repo uses the author's current naming.

## Choose the correct project root

If you already have ONE canonical folder containing the actual Pipeline 2 scripts, configs, tests and working data/output references: use **that folder** as the Codex project root. Do not relocate scripts and destroy relative paths merely to match a diagram.

If your Pipeline 2 materials are scattered, create a new `Aiti_Pipeline2_Workspace/` containing the **entire original active code tree intact** (for example under `pipeline/`), and organize the other material only after checking how code resolves paths. A suggested structure is:

```text
Aiti_Pipeline2_Workspace/
  AGENTS.md
  .gitignore
  README_SETUP.md
  handover/
    POPULATION_PIPELINE_HANDOFF.md
    ORIGINAL_POPULATION_HANDOFF.docx
  prompts/
    01_CODEX_TAKEOVER.md
    02_NEXT_CONTROLLED_TASK.md
  pipeline/                 # actual code tree, only if this is how it is organized
  tests/                    # existing tests, if separate
  data/                     # source references; raw data read-only
    raw/
    calibration/
    qc/
  results/                  # historical/current runs separated, do not overwrite
  reports/
  docs/
```

The proposed folder names `pipeline/`, `data/`, `results/`, `tests/` are examples, NOT claims about your actual folder tree. Do not create duplicates of giant raw data folders. If recordings live elsewhere, preserve original locations and document the paths for Codex; grant access if needed.

## Installation

1. Copy the contents of this starter **into the root of your actual Pipeline 2 project**. Do not copy them over existing `AGENTS.md` without reviewing/merging instructions.
2. Confirm `AGENTS.md`, `handover/`, and `prompts/` are visible at the project root.
3. Inspect `.gitignore` and tailor its three optional raw/generated-directory patterns to the real tree.
4. Open that exact root directory in the **Codex desktop app**.
5. Establish a Git baseline from accepted code/configuration/test documentation (instructions below). Do not track raw PXP/ABF/RLT or huge output trees by default.
6. Start a Codex thread and paste `prompts/01_CODEX_TAKEOVER.md`. Stop after the audit. Do not start heavy recalculations.

## Git baseline — commands to run on your Mac

In Terminal, from your actual Pipeline 2 root:

```bash
pwd
git rev-parse --show-toplevel  # if already in a repo, use its existing root
```

If that reports `not a git repository` **and** you are at the correct project root:

```bash
git init
git branch -M main
```

Next examine what Git proposes to stage. **Do not use `git add .` blindly when large data/output trees exist.**

```bash
git status --short
git add AGENTS.md .gitignore README_SETUP.md handover prompts
# Stage the actual SOURCE CODE, configurations, tests, schema docs and scripts
# from THEIR verified paths (examples only):
# git add pipeline/ tests/ scripts/ configs/
git diff --cached --stat
```

Check that the staged list contains no huge raw input or generated results and includes the accepted code baseline. Then:

```bash
git commit -m "pipeline2: baseline before population analysis finalization"
git tag pipeline2-pre-finalization
git switch -c pipeline2-finalization
git status --short --untracked-files=no
```

On the new branch the tracked tree should be clean. Untracked raw/archive files can remain accessible to Codex. Do not push remotely unless intended.

**If the repository already has commits, do not run `git init` or rewrite existing history.** Use a new branch from the appropriate accepted commit, after checking status.

## Expected first results

Codex will create a repo map, exact data/calibration manifest, stage/output table audit, statistical-unit check, reproducibility assessment and prioritized controlled finish plan. Its first run must NOT edit scientific code/results.
