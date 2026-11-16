#!/usr/bin/env python3
"""Execute the R9 exact-stratum healthy-reference layer from admitted metadata."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from kbuffer_full.population_reference_r9 import (
    matched_resilience, vulnerability_from_matched, reference_group_inference,
    matched_challenge_reference,
)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol-input', type=Path, required=True)
    parser.add_argument('--challenge-input', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--bootstrap', type=int, default=20000)
    parser.add_argument('--seed', type=int, default=20261017)
    parser.add_argument('--run-id', default='')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    final_status = args.output/'STATUS.json'
    if final_status.exists() or (args.output/'protocol_resilience_residuals.csv').exists():
        raise FileExistsError('Never overwrite a prior reference execution; choose a fresh output directory')
    protocol = pd.read_csv(args.protocol_input, dtype={'AnimalID': str, 'RepeatIDsUsed': str})
    reference = matched_resilience(protocol, B=args.bootstrap, seed=args.seed)
    vulnerability = vulnerability_from_matched(reference)
    group = reference_group_inference(reference, vulnerability, seed=args.seed+1)
    for name, table in [
        ('protocol_resilience_residuals', reference.residuals),
        ('healthy_reference_models', reference.reference_models),
        ('healthy_reference_target_folds', reference.reference_folds),
        ('animal_vulnerability_slopes', vulnerability.animals),
        ('matched_reference_group_contrasts', group),
    ]:
        q = table.copy()
        q['RunID'] = args.run_id or args.output.parent.name
        q.to_csv(args.output/(name+'.csv'), index=False)
    np.savez_compressed(args.output/'reference_uncertainty_draws.npz',
                        resilience=reference.residual_draws,
                        resilience_row_id=reference.residuals.ReferenceRowID.to_numpy(int),
                        vulnerability=vulnerability.draws,
                        vulnerability_row_id=np.arange(len(vulnerability.animals)),
                        bootstrap_draw_id=np.arange(args.bootstrap))
    bootstrap_arrays, schedule = {}, []
    for i, ((domain, zt), (ids, counts)) in enumerate(reference.control_bootstrap_counts.items()):
        bootstrap_arrays[f'counts_{i}'] = counts
        schedule.append(dict(ArrayKey=f'counts_{i}', Domain=domain, ZT=int(zt), AnimalIDs=ids))
    np.savez_compressed(args.output/'healthy_animal_bootstrap_counts.npz', **bootstrap_arrays)
    (args.output/'healthy_animal_bootstrap_schedule.json').write_text(json.dumps(schedule, indent=2))
    rows = []
    for key, q in reference.residuals.groupby(['Domain', 'Condition', 'ZT', 'Region', 'ProtocolID'], sort=True):
        rows.append(dict(zip(['Domain', 'Condition', 'ZT', 'Region', 'ProtocolID'], key),
                         NAnimalsInDesign=int(q.AnimalID.nunique()),
                         NJointPeakT1e=int((q.LogLoad.notna() & q.LogT1e.notna()).sum()),
                         NPrimaryReferenceEligible=int(q.PrimaryEligible.sum()),
                         NExtrapolationOnly=int(q.ExtrapolationOnlyResilienceResidual.notna().sum()),
                         MissingStatusCountsJSON=json.dumps(q.ReferenceStatus.value_counts().to_dict(), sort_keys=True)))
    pd.DataFrame(rows).to_csv(args.output/'reference_actual_sample_sizes.csv', index=False)
    challenge_summary = None
    if args.challenge_input:
        challenge = pd.read_csv(args.challenge_input, dtype={'AnimalID': str})
        cr, cd = matched_challenge_reference(challenge, B=args.bootstrap, seed=args.seed)
        cr['RunID'] = args.run_id or args.output.parent.name
        cr.to_csv(args.output/'matched_challenge_healthy_reference.csv', index=False)
        np.savez_compressed(args.output/'challenge_reference_uncertainty_draws.npz',
                            target_minus_control_mean=cd, row_id=np.arange(len(cr)),
                            bootstrap_draw_id=np.arange(args.bootstrap))
        challenge_summary = dict(Rows=len(cr), StatusCounts=cr.ReferenceStatus.value_counts().to_dict())
    status = dict(
        RunID=args.run_id or args.output.parent.name,
        Input=str(args.protocol_input.resolve()), InputSHA256=sha256(args.protocol_input),
        ChallengeInput=str(args.challenge_input.resolve()) if args.challenge_input else None,
        ChallengeInputSHA256=sha256(args.challenge_input) if args.challenge_input else None,
        Bootstrap=args.bootstrap, Seed=args.seed,
        ProtocolSlots=len(reference.residuals),
        Animals=int(reference.residuals.AnimalID.nunique()),
        AnimalRegionRows=len(vulnerability.animals),
        ResilienceStatusCounts=reference.residuals.ReferenceStatus.value_counts().to_dict(),
        VulnerabilityStatusCounts=vulnerability.animals.VulnerabilityStatus.value_counts().to_dict(),
        GroupContrasts=len(group), Challenge=challenge_summary,
        PhysicalCalibrationCertification=False,
        ReferenceInterpretation='Historical unit/session conditional; voltage electrode-response diagnostic',
        GroupUncertainty='Shared Control reference/target animal bootstrap; independent Epileptic target animal bootstrap; paired regions',
        GroupPValueStatus='Not assigned to generated residuals without reference refitting under a valid null',
        ManifoldStatus='SEPARATE_NESTED_MANIFOLD_EXECUTION_REQUIRED; see its own complete status ledger',
    )
    final_status.write_text(json.dumps(status, indent=2, default=str))
    print(json.dumps(status, indent=2, default=str))


if __name__ == '__main__':
    main()
