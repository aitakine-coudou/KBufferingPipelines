Integrated pipeline scientific report build instructions

1. Install XeLaTeX and the Noto Serif, Lato, and DejaVu Sans Mono fonts.
2. From this directory run:
   xelatex -interaction=nonstopmode integrated_pipeline_report.tex
   xelatex -interaction=nonstopmode integrated_pipeline_report.tex
   xelatex -interaction=nonstopmode integrated_pipeline_report.tex
3. The output is integrated_pipeline_report.pdf.

Directory structure required:
- integrated_pipeline_report.tex
- atlas_integrated.tex
- main_figures/
- figures_atlas_stage2/
- figures_atlas_stage3/
- tables/

The integrated atlas contains 206 non-superseded single-panel plots. Twenty-five earlier Stage-2 plots are declared in tables/superseded_stage2_figures.tex and omitted because later analyses superseded them.

Note (repository aggregation): this package was delivered with two byte-identical
copies of the figure atlas, integrated_figure_atlas.pdf and
astrocyte_integrated_figure_atlas.pdf. Only the former is referenced by
build_integrated_atlas.py and integrated_pipeline_report.tex, so the unreferenced
copy was dropped. The report PDF and the atlas it cites are unchanged.
