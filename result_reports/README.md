# Result reports

Eleven self-contained report packages covering successive stages of the three
pipelines. Each one keeps its own README, figure manifest and build sources, so a
package can be read, rebuilt or cited on its own. The PDF named in each row is
the thing to open first.

Three packages arrived as zip archives and have been unpacked here
(`k50_nonzero_kir_zt`, `pipeline_logic_stages3_to338`, and the constellation and
dynamics packages whose zips duplicated their unpacked trees byte for byte).

## Pipeline 1 lineage — stage reports

| Package | Open first | Covers |
|---|---|---|
| `pipeline1_stage2/` | `astrocyte_cell_level_validation_report.pdf` | Cell-level validation, with figure atlas and tables. |
| `pipeline1_stage3.2_integrated/` | `astrocyte_integrated_pipeline_results_methods_report_stage3.2.pdf` | Integrated Results and Methods through Stage 3.2, plus the integrated figure atlas. |
| `pipeline1_stage33/` | `Stage33_Results_Methods.pdf` | Stage 3.3: a 49-page Results/Methods report, a 252-page standalone atlas (`Stage33_Figure_Atlas.pdf`) and 405 newly generated plots in PNG, vector PDF and SVG. Includes the figure manifest, source/candidate aliases and the missing-input register. |
| `pipeline1_full_through_stage3391/` | `Full_Pipeline_Results_Methods_Through_3391.pdf` | The complete pipeline through Stage 3.3.9.1, including the conditional barium branch. `Completion_Figure_Supplement.pdf` adds 38 figures with twenty six-current CONTROL Vm/Ko plates. |
| `pipeline_logic_stages3_to338/` | `Pipeline_Logic_Stages3_to338.pdf` | How the stages fit together: logic flowchart (also as `.mmd` source) and the evidence-and-status ledger. |

## Model analyses

| Package | Open first | Covers |
|---|---|---|
| `model_dynamics_2026_07/` | `report/astrocyte_dynamical_report.pdf` | Dynamical-systems analysis of the minimal astrocyte K⁺-buffering model, reproduced and extended. Runnable: `run_all.sh`, `src/`, `data/`, `tables/`. |
| `model_pedagogical_2026_08/` | `Astrocyte_Model_Scientific_and_Technical_Report_August4.pdf` | The same model presented with scientific method separated from technical implementation. |
| `k_constellation_landscape/` | `K_Constellation_Landscape_Report.pdf` | Potassium-feature constellations and load-response atlas over twenty CONTROL-qualified model astrocytes. `K_Constellation_Explorer.html` is an offline rotatable 3-D projection — open it locally, it embeds its own data and needs no network. |
| `k_dynamics_protocol_comparison/` | `K_Dynamics_Timing_Input_Report.pdf` | Model versions, timing and input: 504 reported model trajectories across finite-reservoir pulses, sustained windows, no-load controls and equal-dose shaped inputs. |
| `k50_nonzero_kir_zt/` | `K50_NonzeroKir_ZT_Report.pdf` | Strong-coupling reduction, nonzero Kir, and ZT-associated potassium dynamics. `ZT_Constellation_Explorer.html` is the matching offline explorer. |

## Manuscript scaffold

| Package | Open first | Covers |
|---|---|---|
| `article_scaffold_plos/` | `Article_FigureMapped_PLOS_Scaffold.pdf` | Pipeline figures mapped onto a PLOS Computational Biology manuscript structure, with `documents/`, `figures/`, `tables/` and `manifests/`. |

## A caution carried by the packages themselves

Several of these reports are explicit about what they do *not* establish — the
constellation atlas plots projections of existing implementations with no
interpolated surface and no one-parameter-at-a-time intervention; the dynamics
package labels its source amplitudes and envelopes as model-input hypotheses
rather than inferred neuronal potassium release, and leaves the population
protocol catalogue marked `[TO VERIFY]`. Read each package's README before
quoting its numbers.

The heaviest tables and LaTeX source bundles are catalogued in `../DATA.md`
rather than committed.
