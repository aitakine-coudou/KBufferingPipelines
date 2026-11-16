from __future__ import annotations

import ast
import importlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _module_definitions(path: Path) -> set[str]:
    tree = ast.parse(path.read_text())
    out: set[str] = set()
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out.add(node.name)
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    out.add(target.id)
    return out


def test_all_stage33_local_import_symbols_exist():
    package = ROOT / "stage33"
    definitions = {p.stem: _module_definitions(p) for p in package.glob("*.py")}
    failures = []
    for path in package.glob("*.py"):
        tree = ast.parse(path.read_text())
        for node in ast.walk(tree):
            if not isinstance(node, ast.ImportFrom) or node.level != 1 or not node.module:
                continue
            target = node.module.split(".")[0]
            if target not in definitions:
                continue
            for alias in node.names:
                if alias.name != "*" and alias.name not in definitions[target]:
                    failures.append((path.name, node.lineno, target, alias.name))
    assert not failures


def test_every_stage33_module_imports():
    for path in sorted((ROOT / "stage33").glob("*.py")):
        if path.name == "__init__.py":
            continue
        importlib.import_module(f"stage33.{path.stem}")


def test_current_mechanism_has_one_canonical_definition():
    definitions = []
    for path in (ROOT / "stage33").glob("*.py"):
        if "current_mechanism" in _module_definitions(path):
            definitions.append(path.name)
    assert definitions == ["phenotypes.py"]


def test_final_design_components_are_present():
    required = [
        "configure_stage33_final.py",
        "run_stage33_final_quickcheck.py",
        "run_stage33_publication.py",
        "run_stage33_vh_low_current_audit.py",
        "run_stage33_vh_enrichment.py",
        "run_stage33_stimulation_profiles.py",
        "run_stage33_profile_structural.py",
        "freeze_stage33_sources.py",
        "calibrate_stage33_classifier.py",
        "build_stage33_source_manifold.py",
        "run_stage33_sobol_convergence.py",
        "run_stage33_operator_basins.py",
        "run_stage33_confirmation.py",
        "run_stage33_sequential_barium.py",
        "verify_stage33_design.py",
        "verify_stage33_corrections.py",
    ]
    assert not [name for name in required if not (ROOT / name).is_file()]


def test_no_absolute_user_path_in_python_sources():
    bad = []
    for path in list((ROOT / "stage33").rglob("*.py")) + list(ROOT.glob("*stage33*.py")):
        text = path.read_text(errors="replace")
        if "/Users/tng/" in text:
            bad.append(str(path.relative_to(ROOT)))
    assert not bad


def test_final_version_marker():
    from stage33._final_version import STAGE33_IMPLEMENTATION_VERSION
    assert STAGE33_IMPLEMENTATION_VERSION.startswith("3.3.4-publication-seed-feasibility")
