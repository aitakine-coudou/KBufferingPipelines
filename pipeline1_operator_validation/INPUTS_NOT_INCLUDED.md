# Inputs not duplicated in this package

The package intentionally excludes raw inputs already supplied by the user:

- complete K-pump ATF archive;
- 18 Optuna SQLite databases and trace CSVs;
- manuscript PDFs.

Edit `pipeline/configs/complete_data_validation.json` or `complete_data_full.json` to point to extracted local copies.
