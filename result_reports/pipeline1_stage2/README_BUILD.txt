Corrected Cell-Level Validation Report - LaTeX source package

Contents
--------
cell_level_validation_report.tex  Main LaTeX source
atlas.tex                         Complete 88-figure atlas
main_figures/                     Thirteen composite main figures
figures_atlas/                    Eighty-eight corrected single-panel figures
tables/                           Generated LaTeX tables and figure manifest

Build
-----
From this directory, run:

  latexmk -xelatex -interaction=nonstopmode -halt-on-error \
    cell_level_validation_report.tex

The source uses Noto Serif, Lato, and DejaVu Sans Mono. On systems without
these fonts, edit the three fontspec lines in the preamble.

The report is a drafting resource for the Results and Methods sections of the
cell-level validation component. It preserves the evidence boundaries stated
in the final corrected pipeline: membrane voltage is the experimental target;
cell-level K_o is model-internal; external Kiani-inspired tags are qualitative.

%%%%%%%%%%%
Criticality gpt link directly related to the generic model, and scale invariance: https://chatgpt.com/g/g-p-69c4dc92689c8191be64a216da8c2942-intro-comments/c/69c2bdab-39d4-8392-aeea-6f16fe212d76

