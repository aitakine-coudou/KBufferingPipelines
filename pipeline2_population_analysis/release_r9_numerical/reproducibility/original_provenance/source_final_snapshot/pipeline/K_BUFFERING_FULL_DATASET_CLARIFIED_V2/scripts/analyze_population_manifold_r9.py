#!/usr/bin/env python3
"""Execute the original exploratory healthy-distance estimator with nested refs."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

from kbuffer_full.population_manifold_r9 import nested_healthy_manifold


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--animal-protocol-input', type=Path, required=True)
    parser.add_argument('--reference-residuals', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--run-id', required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('Nested manifold outputs require a fresh versioned directory')
    a = pd.read_csv(args.animal_protocol_input, dtype={'AnimalID': str, 'DateCode': str})
    r = pd.read_csv(args.reference_residuals, dtype={'AnimalID': str, 'DateCode': str})
    distances, folds = nested_healthy_manifold(a, r)
    assert len(distances) == 176 and distances.AnimalID.nunique() == 45, 'Complete 45-animal/88-region-per-domain status universe required'
    args.output.mkdir(parents=True, exist_ok=False)
    distances['RunID'] = args.run_id
    folds['RunID'] = args.run_id
    distances.to_csv(args.output/'nested_healthy_manifold_distances.csv', index=False)
    folds.to_csv(args.output/'nested_healthy_manifold_outer_folds.csv', index=False)
    counts = distances.groupby(['Domain', 'ZT', 'Region', 'Condition', 'ManifoldStatus'], sort=True).size().reset_index(name='NAnimals')
    counts.to_csv(args.output/'nested_healthy_manifold_actual_sample_sizes.csv', index=False)
    status = dict(RunID=args.run_id, Status='EXECUTED_WITH_EXPLICIT_IDENTIFIABILITY_AND_SUPPORT_STATES',
                  Rows=len(distances), Animals=int(distances.AnimalID.nunique()),
                  EstimatedDistances=int(distances.HealthyManifoldDistance.notna().sum()),
                  StatusCounts=distances.ManifoldStatus.value_counts().to_dict(),
                  CovarianceFoldStatusCounts=folds.CovarianceReferenceStatus.value_counts().to_dict(),
                  AnalysisInputs={str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                                  for path in [args.animal_protocol_input, args.reference_residuals]},
                  Estimator='Original median/MAD robust scaling plus LedoitWolf Mahalanobis distance',
                  Features=['LogEF', 'NestedResilienceResidual', 'LogExposurePerPeak'],
                  NestedResidualDefinition='Outer animal removed entirely; healthy training own-inner-LOO; target mean inner-LOO prediction',
                  RecoveryTrainingSize='NControl-2 in every inner model',
                  Eligibility='all required outer fits; no extrapolation; at least4 independent complete vectors; full3D empirical rank',
                  GroupInference='NOT_PERFORMED; exploratory point distances with insufficient justified total uncertainty model',
                  Uncertainty='Outer fold spread is a diagnostic, not a confidence interval', PhysicalCalibrationCertification=False)
    (args.output/'STATUS.json').write_text(json.dumps(status, indent=2))
    print(json.dumps(status, indent=2))


if __name__ == '__main__':
    main()
