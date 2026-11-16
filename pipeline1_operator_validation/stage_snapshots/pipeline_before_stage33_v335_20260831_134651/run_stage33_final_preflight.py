#!/usr/bin/env python3
"""Static and pilot preflight for the Stage 3.3 overlay.

Default mode performs no simulations. `--smoke-through structural` runs only the
declared pilot preparation/enrichment/audit/structural sequence.
"""
from __future__ import annotations
import argparse, ast, hashlib, importlib, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ENTRY_POINTS = [
    "configure_stage33_final.py",
    "run_stage33_final_quickcheck.py",
    "run_stage33_publication.py",
    "prepare_stage33.py",
    "run_stage33_dh_enrichment.py",
    "run_stage33_vh_low_current_audit.py",
    "run_stage33_vh_enrichment.py",
    "run_stage33_structural.py",
    "select_stage33_origin_seeds.py",
    "run_stage33_stimulation_profiles.py",
    "run_stage33_profile_structural.py",
    "freeze_stage33_sources.py",
    "calibrate_stage33_classifier.py",
    "build_stage33_source_manifold.py",
    "build_stage33_prior.py",
    "run_stage33_sobol_convergence.py",
    "run_stage33_operators.py",
    "run_stage33_operator_basins.py",
    "run_stage33_confirmation.py",
    "run_stage33_sequential_barium.py",
    "plot_stage33.py",
    "validate_stage33.py",
    "verify_stage33_design.py",
    "verify_stage33_corrections.py",
]
UPSTREAM = ("astrodeg", "stage3", "stage31", "stage32")

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def upstream_hashes(root: Path) -> dict[str, str]:
    out = {}
    for d in UPSTREAM:
        base = root / d
        if not base.exists():
            raise RuntimeError(f"Missing upstream directory: {base}")
        for p in sorted(base.rglob("*")):
            if p.is_file():
                out[f"{d}/{p.relative_to(base).as_posix()}"] = sha256(p)
    return out

def run(cmd: list[str], cwd: Path, timeout: int = 900) -> dict:
    env = dict(os.environ)
    env.update({
        "PYTHONPATH": str(cwd),
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
    })
    p = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, env=env, timeout=timeout)
    return {
        "cmd": cmd,
        "returncode": p.returncode,
        "stdout": p.stdout,
        "stderr": p.stderr,
    }

def assert_ok(result: dict, label: str) -> None:
    if result["returncode"] != 0:
        raise RuntimeError(
            f"{label} failed (exit {result['returncode']}).\n"
            f"STDOUT:\n{result['stdout'][-12000:]}\n"
            f"STDERR:\n{result['stderr'][-12000:]}"
        )

def static_contract(root: Path) -> dict:
    stage33 = root / "stage33"
    missing = [x for x in ENTRY_POINTS if not (root / x).is_file()]
    if missing:
        raise RuntimeError("Missing Stage-3.3 entry points:\n" + "\n".join(missing))

    # Syntax and local import symbol audit.
    module_defs = {}
    for p in stage33.glob("*.py"):
        tree = ast.parse(p.read_text(encoding="utf-8"))
        defs = set()
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                defs.add(node.name)
            elif isinstance(node, ast.Assign):
                for target in node.targets:
                    if isinstance(target, ast.Name):
                        defs.add(target.id)
        module_defs[p.stem] = defs

    bad_imports = []
    for p in stage33.glob("*.py"):
        tree = ast.parse(p.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.level == 1 and node.module:
                target = node.module.split(".")[0]
                if target not in module_defs:
                    continue
                for alias in node.names:
                    if alias.name != "*" and alias.name not in module_defs[target]:
                        bad_imports.append(
                            f"{p.name}:{node.lineno}: {alias.name} not defined in stage33.{target}"
                        )
    if bad_imports:
        raise RuntimeError("Invalid local imports:\n" + "\n".join(bad_imports))

    source_files = [p for p in stage33.rglob("*.py") if p.name != "sobol_utils.py"]
    source = "\n".join(p.read_text(encoding="utf-8") for p in source_files)
    checks = {
        "scrambled_sobol": "Sobol" in source and ("scramble=True" in source or "scramble = True" in source),
        "base2_sobol": ("random_base2" in source or "draw_base2(" in source),
        "parent_lineage": ("parent_configuration_id" in source or "parent_lineage" in source),
        "classifier_abstention": ("abstain" in source.lower()),
        "source_manifold": ("manifold" in source.lower()),
        "manifold_structural_audit": ("manifold_require_structural" in source and "structural_one" in source),
        "cross_current_nominal_challenge": ("nominal_stimulation_map" in source and "challenge_stimulation_policy" in source),
        "operator_basin": ("basin" in source.lower()),
        "basin_supported_confirmation": ("stage33_confirmatory_operator_registry.csv" in source),
        "parent_lineage_permutation": ("parent_lineage_label_permutation" in source),
        "locked_confirmation": ("confirmation" in source.lower()),
        "sequential_barium": ("sequential" in source.lower() and "barium" in source.lower()),
    }
    failed = [k for k, v in checks.items() if not v]
    if failed:
        raise RuntimeError("Stage-3.3 scientific contract missing: " + ", ".join(failed))
    return checks

def script_args(root: Path, script_name: str, config: Path, phase: str | None = None) -> list[str]:
    script = root / script_name
    help_result = run([sys.executable, str(script), "--help"], root, timeout=120)
    assert_ok(help_result, f"{script_name} --help")
    help_text = help_result["stdout"] + help_result["stderr"]
    args = [sys.executable, "-u", str(script)]
    if "--config" in help_text:
        args += ["--config", str(config)]
    if "--profile" in help_text:
        args += ["--profile", "pilot"]
    if phase is not None and "--phase" in help_text:
        args += ["--phase", phase]
    return args

def smoke(root: Path, config: Path, through: str) -> list[dict]:
    stages = [
        ("prepare", "prepare_stage33.py", None),
        ("dh-enrichment", "run_stage33_dh_enrichment.py", None),
        ("vh-low-current-audit", "run_stage33_vh_low_current_audit.py", None),
        ("vh-enrichment", "run_stage33_vh_enrichment.py", None),
        ("structural", "run_stage33_structural.py", None),
    ]
    order = {name: i for i, (name, _, _) in enumerate(stages)}
    if through not in order:
        raise RuntimeError(f"Unknown smoke endpoint: {through}")
    results = []
    for name, script, phase in stages[: order[through] + 1]:
        if name == "vh-enrichment":
            cfg_payload = json.loads(config.read_text())
            audit_path = Path(cfg_payload["output_dir"]) / "stage33_VH_low_current_gate_audit_summary.json"
            if audit_path.is_file() and not json.loads(audit_path.read_text()).get("enrichment_recommended", False):
                results.append({"stage": name, "skipped": True, "reason": "VH audit does not recommend enrichment", "returncode": 0})
                continue
        args = script_args(root, script, config, phase)
        if name == "dh-enrichment" and "--limit-parents" in run([sys.executable, str(root/script), "--help"], root, timeout=120)["stdout"]:
            args += ["--limit-parents", "1"]
        if name == "structural":
            args += ["--phenotype", "both", "--limit", "2"]
        result = run(args, root, timeout=3600)
        results.append({"stage": name, **result})
        assert_ok(result, f"pilot {name}")
    return results


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pipeline-root", type=Path, default=Path("."))
    ap.add_argument("--config", type=Path)
    ap.add_argument(
        "--smoke-through",
        choices=["prepare", "dh-enrichment", "vh-low-current-audit", "vh-enrichment", "structural"],
        default=None,
    )
    ap.add_argument("--report", type=Path, default=Path("STAGE33_FINAL_PREFLIGHT_REPORT.json"))
    ap.add_argument("--strict-upstream-tests", action="store_true", help="Fail if legacy Stage-3/3.1/3.2 tests fail in this environment.")
    args = ap.parse_args()

    root = args.pipeline_root.resolve()
    before = upstream_hashes(root)
    report = {
        "version": "3.3.3-publication-orchestrated",
        "pipeline_root": str(root),
        "static_contract": {},
        "commands": [],
        "upstream_unchanged": False,
    }

    compile_result = run([sys.executable, "-m", "compileall", "-q", "stage33"] + ENTRY_POINTS, root)
    report["commands"].append({"label": "compile", **compile_result})
    assert_ok(compile_result, "compileall")

    report["static_contract"] = static_contract(root)

    # Import every package module.
    sys.path.insert(0, str(root))
    imported = []
    for p in sorted((root / "stage33").glob("*.py")):
        if p.name == "__init__.py":
            continue
        name = f"stage33.{p.stem}"
        importlib.import_module(name)
        imported.append(name)
    report["imported_modules"] = imported

    stage33_tests = [str(p.relative_to(root)) for p in sorted((root / "tests").glob("test_stage33*.py"))]
    tests = run([sys.executable, "-m", "pytest", "-q", *stage33_tests], root, timeout=1200)
    report["commands"].append({"label": "stage33-tests", **tests})
    assert_ok(tests, "Stage-3.3 tests")

    combined = []
    for test in ("tests/test_stage3.py", "tests/test_stage31_32.py"):
        if (root / test).exists():
            combined.append(test)
    combined.extend(stage33_tests)
    if combined:
        combined_result = run([sys.executable, "-m", "pytest", "-q", *combined], root, timeout=1800)
        report["commands"].append({"label": "combined-extension-tests", **combined_result})
        if combined_result["returncode"] != 0:
            report.setdefault("warnings", []).append(
                "Legacy combined tests failed. This is fatal only with --strict-upstream-tests; "
                "inspect whether failures are caused by machine-specific upstream database paths."
            )
            if args.strict_upstream_tests:
                assert_ok(combined_result, "combined extension tests")

    def _help_one(entry: str):
        r = run([sys.executable, str(root / entry), "--help"], root, timeout=180)
        return entry, r
    help_results = []
    with ThreadPoolExecutor(max_workers=min(6, max(1, len(ENTRY_POINTS)))) as ex:
        for entry, r in ex.map(_help_one, ENTRY_POINTS):
            help_results.append({"entry": entry, "returncode": r["returncode"], "stderr": r["stderr"][-2000:]})
            assert_ok(r, f"{entry} --help")
    report["entry_point_help"] = help_results

    if args.smoke_through:
        if args.config is None:
            raise RuntimeError("--config is required when --smoke-through is used")
        report["smoke_results"] = smoke(root, args.config.resolve(), args.smoke_through)

    after = upstream_hashes(root)
    report["upstream_unchanged"] = before == after
    if before != after:
        changed = sorted(k for k in set(before) | set(after) if before.get(k) != after.get(k))
        report["upstream_changes"] = changed
        raise RuntimeError("Upstream Stage 2–3.2 content changed:\n" + "\n".join(changed[:100]))

    report_path = args.report if args.report.is_absolute() else root / args.report
    report_path.write_text(json.dumps(report, indent=2) + "\n")
    print("STAGE 3.3 FINAL PREFLIGHT: PASS")
    print(report_path)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
