#!/usr/bin/env bash
set -euo pipefail
python build_integrated_atlas.py
xelatex -interaction=nonstopmode -halt-on-error integrated_pipeline_report.tex
xelatex -interaction=nonstopmode -halt-on-error integrated_pipeline_report.tex
xelatex -interaction=nonstopmode -halt-on-error integrated_pipeline_report.tex
