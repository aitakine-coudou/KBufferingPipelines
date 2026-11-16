# Final data ambiguity audit after Kabeer clarification

## Verdict

No unresolved **human/acquirer ambiguity** remains that prevents the primary full-dataset analysis. The final cohort contains 46 animals/date folders. One candidate date (`Control ZT3 250401`) is retained in the audit ledger but excluded from the primary cohort because it is absent from Kabeer's final ZT3-control Excel ledger and the subsequently added `240430` and `240502` folders are the intended additions.

The items below are now executable preprocessing/QC rules rather than unanswered questions.

| Item | Final decision | Pipeline enforcement | Remaining status |
|---|---|---|---|
| Control ZT3 cohort | Include 230925, 230926, 231002, 231003, 231010, 240430, 240502; exclude 250401 | `Cohort_Final.csv`; exact cell count check | Resolved |
| Control ZT8 240213 | `Redo_Experiment_13.pxp` | Manifest override | Resolved |
| Control ZT8 240214 | `Redo_Experiment_14.pxp` | Manifest override | Resolved |
| Pilo ZT8 240515 | Main physiology from DAT; K4 before interruption, K1 after; exclude DH 10Hz30 repeat 2 | Calibration segment ledger + DAT fallback + fail-closed check | Resolved; automated calibration gate |
| Pilo ZT8 250415 | Include because present in Excel; use full `250415_ZT8_Pilo_Experiment.pxp`, not partial workspace | Manifest override; LOO sensitivity due absent notebook | Resolved |
| Pilo ZT8 250505/250506 | Oscillation is noise, not automatic invalidity | Robust zeroing/denoising plus binomial-100 sensitivity gate | Resolved; automated stability gate |
| Pilo ZT8 250506 VH | Region is ventral; electrode layer is stratum oriens near CA2 | Metadata + exclusion sensitivity, not cohort exclusion | Resolved |
| Pilo ZT15 250402 | PXP filename date 250401 belongs to the 02-Apr / 250402 animal | Date alias in ledger | Resolved |
| Control ZT15 duplicate 240326 | Second spreadsheet label means 240411 | Drive date is authoritative | Resolved |
| Pilo ZT15 duplicate 250121 | Second spreadsheet label means 250122 | Drive date is authoritative | Resolved |
| 2.5-Hz label variants | All mean 2.5 Hz for 40 s | Canonical protocol ID `2.5Hz_40s` | Resolved |
| 100-Hz train | Primarily LFP conditioning | Excluded from primary K/robustness; retained separately | Resolved |
| One usable trial | Sufficient for animal-protocol phenotype | Aggregated with `TechnicalRepeatCount=1`; excluded only from repeatability estimate | Resolved |
| Pilo ZT15 250424 missing stored K waves | Use raw DAT/PXP voltage and same-date VH calibration provenance | DAT calibration fallback; minimum-three-protocol gate | No human question; automated gate |
| Pilo ZT3 240516 | VH only | Include marginal VH; omit paired DH–VH contrast | Resolved |
| Pilo ZT8 250128 | DH only | Include marginal DH; omit paired DH–VH contrast | Resolved |

## Automated gates that must pass locally

1. Fresh scan discovers 47 candidate date folders and applies 46 primary inclusions.
2. New control dates `240430` and `240502` extract successfully from their local DAT/PXP files.
3. Every expected animal-region has a valid 10-Hz/30-s response.
4. Every animal-region used for primary robustness has at least three of the four non-100-Hz protocols.
5. Pilo `240515` DH 5-Hz/20-s and 2.5-Hz/40-s are recovered from DAT and calibrated with the post-switch K1 relationship.
6. Pilo `240515` DH 10-Hz/30-s repeat 2 remains excluded; repeat 1 is sufficient.
7. Pilo `250424` VH 5-Hz/20-s and 2.5-Hz/40-s receive a traceable same-date calibration or are omitted from calibrated robustness without affecting raw-voltage analysis.
8. For `230925`, `250505`, and `250506`, standard and binomial-100-smoothed kinetic landmarks pass the predefined stability gate.
9. The primary K input contains no 100-Hz rows.
10. No final PXP override points to a nonexistent file.

A local failure of one of these gates is a file/processing issue to inspect, not a remaining ambiguity in Kabeer's answers.
