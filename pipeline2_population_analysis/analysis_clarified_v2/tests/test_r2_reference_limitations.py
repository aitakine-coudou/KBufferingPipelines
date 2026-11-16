"""Known scientific limitation: an intentionally failing, unsuppressed oracle.

Do not mark this expectedFailure or change the estimator to make it green.
The existing exploratory manifold's derived input residuals do not undergo a
nested animal holdout. Its output cannot certify an independent reference.
"""
from __future__ import annotations

import json
import unittest

import numpy as np

from test_r2_statistics import reference_fixture, stats


class ReferenceLimitations(unittest.TestCase):
    def test_MANIFOLD_no_heldout_outcome_in_reference_through_derived_features(self):
        data = reference_fixture()
        heldout = data.AnimalID.eq("Control_ZT3_230925")
        original, _ = stats.healthy_reference_resilience(data)
        changed = data.copy(); changed.loc[heldout, "T1e_Direct_s"] *= 7.
        perturbed, _ = stats.healthy_reference_resilience(changed)
        # Keep the evaluated point exactly fixed, so any distance change comes
        # from the reference's dependence on this held-out animal's outcome.
        for name in ["T1e_Direct_s", "LogT1e", "PrimaryResilienceResidual", "ResilienceResidual"]:
            perturbed.loc[heldout, name] = original.loc[heldout, name]
        first, _ = stats.healthy_manifold(original)
        second, _ = stats.healthy_manifold(perturbed)
        first = first[first.AnimalID.eq("Control_ZT3_230925")].set_index("Region")
        second = second[second.AnimalID.eq("Control_ZT3_230925")].set_index("Region")
        print(json.dumps({"Status": "EXPLORATORY_NOT_VALIDATED", "AnimalID": "Control_ZT3_230925",
                          "OriginalDistances": first.HealthyManifoldDistance.to_dict(),
                          "AfterHeldoutOutcomePerturbation_QueryFixed": second.HealthyManifoldDistance.to_dict()}, indent=2))
        np.testing.assert_allclose(first.HealthyManifoldDistance, second.HealthyManifoldDistance,
                                   rtol=1e-10, atol=1e-10,
                                   err_msg="Held-out outcome changes the reference through other animals' derived residuals")


if __name__ == "__main__": unittest.main(verbosity=2)
