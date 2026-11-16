#!/usr/bin/env python3
"""Generate local Stage 3.3 configs from the packaged templates.

The source templates are never overwritten. The generated configs are machine-specific
and should not be committed as evidence products.
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
from typing import Any

PATH_ALIASES = {
    "stage2": ("stage2_results", "stage2_root", "stage2_result_root"),
    "stage3": ("stage3_results", "stage3_root", "stage3_result_root"),
    "stage31_32": (
        "stage31_32_results", "stage31_32_root", "stage31_results",
        "stage32_results", "stage31_stage32_results",
    ),
    "output": ("output_dir", "output_root", "stage33_results", "stage33_output_dir"),
    "heavy": (
        "heavy_screen", "heavy_screen_file", "previous_full_screen",
        "stage32_full_screen_predictions", "stage32_heavy_screen",
    ),
}

def load(path: Path) -> dict:
    data = json.loads(path.read_text())
    if not isinstance(data, dict):
        raise SystemExit(f"Configuration is not a JSON object: {path}")
    return data

def normalize_key(key: str) -> str:
    return "".join(ch for ch in key.lower() if ch.isalnum() or ch == "_")

def replace(obj: Any, replacements: dict[str, str]) -> Any:
    if isinstance(obj, dict):
        out = {}
        for key, value in obj.items():
            nk = normalize_key(key)
            selected = None
            for group, aliases in PATH_ALIASES.items():
                if any(normalize_key(a) == nk for a in aliases):
                    selected = replacements.get(group)
                    break
            # Accept descriptive variants such as stage2_results_dir or
            # previous_stage32_full_screen_predictions_path.
            if selected is None:
                compact = nk.replace("_", "")
                if "stage31" in compact or "stage32" in compact:
                    if any(token in compact for token in ("result", "root", "dir", "path")):
                        selected = replacements.get("stage31_32")
                elif "stage3" in compact and "stage33" not in compact:
                    if any(token in compact for token in ("result", "root", "dir", "path")):
                        selected = replacements.get("stage3")
                elif "stage2" in compact:
                    if any(token in compact for token in ("result", "root", "dir", "path")):
                        selected = replacements.get("stage2")
                elif "output" in compact and any(token in compact for token in ("result", "root", "dir", "path")):
                    selected = replacements.get("output")
                elif ("heavy" in compact or "fullscreen" in compact) and any(token in compact for token in ("file", "path", "prediction")):
                    selected = replacements.get("heavy")
            if selected is None and isinstance(value, (dict, list)):
                out[key] = replace(value, replacements)
            elif selected is None:
                out[key] = value
            else:
                out[key] = selected
        return out
    if isinstance(obj, list):
        return [replace(x, replacements) for x in obj]
    return obj

def find_templates(root: Path) -> tuple[Path, Path]:
    configs = root / "configs"
    q = sorted(configs.glob("*stage33*quick*.json"))
    p = sorted(configs.glob("*stage33*publication*.json"))
    if not q:
        q = sorted(configs.glob("*stage33*pilot*.json"))
    if not p:
        p = [x for x in sorted(configs.glob("*stage33*.json")) if x not in q]
    if not q or not p:
        raise SystemExit(
            "Could not identify both quickcheck and publication Stage-3.3 templates. "
            "Pass --quick-template and --publication-template explicitly."
        )
    return q[0], p[0]

def require_dir(path: Path, label: str) -> Path:
    path = path.expanduser().resolve()
    if not path.is_dir():
        raise SystemExit(f"{label} is not a directory: {path}")
    return path

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pipeline-root", type=Path, default=Path("."))
    ap.add_argument("--stage2-results", type=Path, required=True)
    ap.add_argument("--stage3-results", type=Path, required=True)
    ap.add_argument("--stage31-32-results", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--heavy-screen", type=Path, default=None)
    ap.add_argument("--quick-template", type=Path)
    ap.add_argument("--publication-template", type=Path)
    ap.add_argument("--quick-output", type=Path, default=Path("configs/stage33_local_quickcheck.json"))
    ap.add_argument("--publication-output", type=Path, default=Path("configs/stage33_local_publication.json"))
    args = ap.parse_args()

    root = require_dir(args.pipeline_root, "pipeline root")
    s2 = require_dir(args.stage2_results, "Stage-2 results")
    s3 = require_dir(args.stage3_results, "Stage-3 results")
    s3132 = require_dir(args.stage31_32_results, "Stage-3.1/3.2 results")
    output = args.output_dir.expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)

    if args.heavy_screen is not None:
        heavy = args.heavy_screen.expanduser().resolve()
        if not heavy.is_file():
            raise SystemExit(f"Heavy screen file does not exist: {heavy}")
    else:
        matches = list(s3132.rglob("stage32_shared_operator_predictions_full_screen.csv.gz"))
        heavy = matches[0].resolve() if matches else None

    if args.quick_template and args.publication_template:
        qt = args.quick_template.resolve()
        pt = args.publication_template.resolve()
    else:
        auto_q, auto_p = find_templates(root)
        qt = args.quick_template.resolve() if args.quick_template else auto_q
        pt = args.publication_template.resolve() if args.publication_template else auto_p

    replacements = {
        "stage2": str(s2),
        "stage3": str(s3),
        "stage31_32": str(s3132),
        "output": str(output),
    }
    if heavy is not None:
        replacements["heavy"] = str(heavy)

    quick = replace(load(qt), replacements)
    publication = replace(load(pt), replacements)

    qout = args.quick_output if args.quick_output.is_absolute() else root / args.quick_output
    pout = args.publication_output if args.publication_output.is_absolute() else root / args.publication_output
    qout.parent.mkdir(parents=True, exist_ok=True)
    pout.parent.mkdir(parents=True, exist_ok=True)
    qout.write_text(json.dumps(quick, indent=2) + "\n")
    pout.write_text(json.dumps(publication, indent=2) + "\n")

    print(f"Quickcheck config:  {qout}")
    print(f"Publication config: {pout}")
    print(f"Heavy screen:       {heavy if heavy else 'not found; prior builder must use global-only fallback'}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
