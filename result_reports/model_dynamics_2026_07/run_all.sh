#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python src/run_piecewise.py | tee logs/run_piecewise.log
python src/run_sustained_core.py | tee logs/run_sustained_core.log
python src/run_scans.py | tee logs/run_scans.log
python src/run_refinements.py | tee logs/run_refinements.log
python src/run_poincare_odeint.py | tee logs/run_poincare.log
python src/report_assets.py | tee logs/report_assets.log
cd report
pdflatex -interaction=nonstopmode -halt-on-error astrocyte_dynamical_report.tex
pdflatex -interaction=nonstopmode -halt-on-error astrocyte_dynamical_report.tex
pdflatex -interaction=nonstopmode -halt-on-error astrocyte_dynamical_report.tex
