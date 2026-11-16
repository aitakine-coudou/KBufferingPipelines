# Pipeline 2 numerical scientific release

Start with `results/SCIENTIFIC_ACCEPTANCE.md` and `RELEASE_STATUS.json`. The release preserves the supported advanced animal-level phenotypes, explicit missingness and source/calibration qualifications. V and historical hKU are separate domains; physical mM and absolute resting K are not certified.

The authoritative animal-protocol database is `data/animal_protocol_metrics.csv`; the complete vectors are `data/animal_region_phenotype_vectors.csv`. `sample_sizes`, `statistics`, `challenge`, `reference`, `sensitivities` and `figures` contain the corresponding reviewed results. Six ZT×Region strata show both conditions, hence twelve group cells per domain. Technical trials never increase biological n.

Run `python3 reproducibility/verify_release.py` to verify every packaged byte and the database/vector contracts without scientific dependencies or access to recordings. See `reproducibility/REPRODUCE.md` for the separate numerical-analysis commands. Original raw recordings remain external and read-only, identified by recorded hashes; raw re-extraction is not required to reproduce the released inference from its accepted features.

This is a checksum-frozen scientific delivery, not a Git commit or a claim that every legacy runner is safe. The accepted entry points and remaining limitations are explicit in the acceptance report. No staging, commit, merge or push was performed.
