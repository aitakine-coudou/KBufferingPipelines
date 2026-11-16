# Rebuild the main LaTeX report

The main source is `main.tex`, generated from the supplied previous-report preamble and `report_body.tex`. Run `python scripts/build_stage33_report.py` from the bundle root to rebuild tables, atlas, HTML gallery and the main PDF. The compiled deliverable is at `../Stage33_Results_Methods.pdf`.

Manual compile: from this directory, run `xelatex -interaction=nonstopmode -halt-on-error main.tex` three times, then copy `main.pdf` to the bundle root under the report filename. Font families are referenced by name and are not distributed.

The current prose documents the uploaded numerical snapshot. New result inputs require a scientific text review; compilation alone cannot decide new conclusions.
