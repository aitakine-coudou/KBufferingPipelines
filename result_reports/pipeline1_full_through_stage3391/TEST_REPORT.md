# Reporting validation and scope

Date: 2026-09-17.

## What was checked

The reporting-only test suite passed **16 tests**. It checks:
- byte identity of 31 downloaded completion inputs against the source register;
- catalogue counts and retention of the 20-source versus 8-source scopes;
- all 2,652 conditional-score records and the 442 primary-predictive scenario/gamma combinations;
- numerator and conditional/original-denominator arithmetic;
- 12 primary positive scenario/gamma records, all at the sampled gamma 0.0003;
- absence of any all-frozen or all-original full-profile success;
- preservation of undefined strict conditional scores where VH has no entrants;
- separate partial coverage counts;
- six complete second-layer peak matches and zero first-/second-layer intersection;
- exact source-to-display-label correspondence;
- manifold evaluation counts;
- the recorded Stage338 stopping result;
- all 38 completion figures and their hashes;
- absence of peak/classifier selection in the stored Stage339 first-layer flags.

The tests are in `tests/test_reporting_snapshot.py`.

## PDF checks

The main report contains 112 pages, 43 Results sections, 39 Methods sections,
48 numbered main-text figures and 31 numbered tables.

The completion figure supplement contains 40 pages and 38 newly generated plots,
including twenty saved six-current CONTROL voltage/potassium plates.

Both PDFs were rendered with PyMuPDF. The cover, flowchart, source qualification,
manifold, conditional-denominator table/figure, Methods equations and representative
trajectory plates were visually inspected. The final LaTeX compilation reports no
undefined references, missing characters or overfull boxes. An all-page text scan
found no unresolved `??` references.

## What was not done

No ODE integration, numerical revalidation, code correction, source relabeling,
new drug-operator optimization or corrected-result substitution was performed.

Passing these reporting checks means the draft faithfully transcribes and aggregates
the selected archived records. It does not certify the numerical or biological validity
of the code and simulations that originally produced those records.

The original reports and the completion results are identified separately in the
source register. Missing full-search results are not inferred from implementation
instructions. The user's independent revalidation work is excluded from this edition.
