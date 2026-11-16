"""Fresh-run guard and start/failure provenance; no scientific computation."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def start(run, base, clarified):
    provenance = run / "provenance"
    provenance.mkdir(exist_ok=True)
    status = {"Status": "RUNNING", "RunID": run.name, "RunRoot": str(run), "StartedUTC": utc_now(),
              "PythonExecutable": sys.executable, "Python": sys.version, "Platform": platform.platform(),
              "CachePolicy": "NEW_RUN_NO_HISTORICAL_CACHE_REUSE"}
    (provenance / "RUN_STATUS.json").write_text(json.dumps(status, indent=2))
    (provenance / "python_version.txt").write_text(sys.version + "\n")
    freeze = subprocess.run([sys.executable, "-m", "pip", "freeze"], check=True, capture_output=True, text=True)
    (provenance / "environment_freeze.txt").write_text(freeze.stdout)
    workspace = clarified.resolve().parents[1]
    roots = [base / "src", base / "config", clarified / "scripts", clarified / "config",
             workspace / "updated_handover"]
    paths = {p for root in roots for p in root.rglob("*") if p.is_file() and p.suffix in {".py", ".csv", ".md", ".json"}}
    paths.update([clarified / "run_clarified_full_dataset.sh", workspace / "AGENTS.md"])
    hashes = {str(p.resolve()): digest(p) for p in sorted(paths) if p.is_file()}
    (provenance / "source_config_sha256.json").write_text(json.dumps(hashes, indent=2))
    for name, args in [("git_head.txt", ["rev-parse", "HEAD"]), ("git_diff.patch", ["diff", "--binary"])]:
        result = subprocess.run(["git", "-C", str(workspace), *args], capture_output=True, text=True)
        (provenance / name).write_text(result.stdout if result.returncode == 0 else result.stderr)


def finish(run, exit_code, stage):
    provenance = run / "provenance"
    path = provenance / "RUN_STATUS.json"
    state = json.loads(path.read_text()) if path.exists() else {"RunID": run.name, "RunRoot": str(run)}
    state.update(Status="COMPLETED" if exit_code == 0 else "FAILED", ExitCode=exit_code,
                 LastStage=stage, FinishedUTC=utc_now())
    path.write_text(json.dumps(state, indent=2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["start", "finish"])
    parser.add_argument("--run-root", required=True, type=Path)
    parser.add_argument("--base", type=Path); parser.add_argument("--clarified", type=Path)
    parser.add_argument("--exit-code", type=int); parser.add_argument("--stage")
    args = parser.parse_args()
    if args.action == "start": start(args.run_root, args.base, args.clarified)
    else: finish(args.run_root, args.exit_code, args.stage)


if __name__ == "__main__": main()
