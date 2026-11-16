
# Submission-ready figure package

This package was built from `/mnt/data/all results.zip` and maps the generated pipeline figures to the revised PLOS Computational Biology manuscript structure developed in the conversation.

## Main files

- `Article_FigureMapped_PLOS_Scaffold.tex`: LaTeX manuscript scaffold with hard-coded figure filenames and captions.
- `figures/main/*.png` and `figures/main/*.tif`: composite main figures Fig 1-Fig 9.
- `figures/supplementary/*.png` and `*.tif`: grouped supplementary composites.
- `figures/source_panels/`: all deduplicated source plots copied from the pipeline outputs, plus the generated model schematic.
- `tables/`: copied CSV tables from the pipeline outputs.
- `documents/`: copied markdown, LaTeX, JSON, and PDF source documents from the pipeline folders.
- `manifests/main_figure_manifest.csv`: main figure titles, captions, section placement, Marr levels, and source panels.
- `manifests/supplementary_figure_manifest.csv`: grouped supplementary figure manifests.
- `manifests/all_generated_plots_to_article_sections.csv`: every deduplicated generated plot mapped to a manuscript section.
- `manifests/documents_and_tables_inventory.csv`: inventory of all copied documents/tables.

## Organization decision

The Results are experimental-first. Marr's scheme is used as the hidden logical architecture: experimental data define the observable biological implementation and computational target; the reduced model defines the algorithmic/dynamical level; accepted ensembles and latent mode analyses define the inference boundary; hidden Ko recovery and virtual perturbation provide falsifiable predictions.

## Caveats

- I used the non-smoked/final outputs when available and used `outputs_smoked` only for plots missing in the non-smoked folders, mainly representative experimental traces.
- Exact duplicate plots were deduplicated in `figures/source_panels/`, but the duplicate source paths are retained in `manifests/all_generated_plots_to_article_sections.csv`.
- Figure 2A is a generated schematic based on the supplied model-description text because no generated model schematic image was present in the zip.
- This is a submission-ready scaffold, not the final prose of the manuscript. Final author metadata, exact animal/cell counts, figure permissions, code links, and PLOS formatting details still need author verification.
