# Revision 2 response and manuscript package

This package contains a draft response letter and a first LaTeX draft of the revised manuscript structure.

## Files

- `Response_to_Reviewers_draft.md`: full point-by-point response in editable Markdown.
- `Response_to_Reviewers_draft.tex`: LaTeX version of the response letter.
- `Revised_Manuscript_FirstDraft_V2.tex`: first-draft revised manuscript in LaTeX, built on the Version2 model-description logic and expanded with the new analysis structure.
- `Version2_1St-draft_original_uploaded.tex`: the uploaded Version2 draft copied for traceability.
- `figure_manifest.csv`: all figure files/placeholders used in the draft.
- `table_manifest.csv`: all CSV tables/placeholders used in the draft.
- `reviewer_remark_to_figure_table_map.csv`: reviewer remark to figure/table/evidence mapping.

## Notes

The LaTeX manuscript uses `\FigMaybe{...}` placeholders. It will compile even if the figure files are not yet copied into the `figures/` folder; once figures are generated, place them under `figures/` using the filenames in `figure_manifest.csv`.

Before journal submission, fill bracketed author-specific metadata such as animal age, exact animal/cell counts, CRediT contributions, and Figure 3A photo permission confirmation.
