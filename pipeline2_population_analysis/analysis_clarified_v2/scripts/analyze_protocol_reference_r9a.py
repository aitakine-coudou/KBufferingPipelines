#!/usr/bin/env python3
"""Execute protocol-family references from preserved R9 tables/joint draws."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from kbuffer_full.protocol_reference_r9a import (
    KEYS, validate_saved_reference, equal100_vulnerability,train_extension_residual,
    mixed_equal_comparison,group_inference,
)


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seed',type=int,default=20261018)
    p.add_argument('--run-id',default='')
    a=p.parse_args()
    names=['protocol_resilience_residuals.csv','healthy_reference_target_folds.csv',
           'reference_uncertainty_draws.npz','healthy_animal_bootstrap_counts.npz',
           'healthy_animal_bootstrap_schedule.json','animal_vulnerability_slopes.csv']
    files={n:a.reference/n for n in names}
    if a.output.exists() and any(a.output.iterdir()):
        raise FileExistsError('Choose a fresh empty protocol-reference output directory')
    d=pd.read_csv(files['protocol_resilience_residuals.csv'],dtype={'AnimalID':str,'RepeatIDsUsed':str})
    folds=pd.read_csv(files['healthy_reference_target_folds.csv'])
    z=np.load(files['reference_uncertainty_draws.npz'])
    if not np.array_equal(z['resilience_row_id'],d.ReferenceRowID.to_numpy(int)):
        raise ValueError('Frozen draw row IDs differ from protocol table')
    if not np.array_equal(z['bootstrap_draw_id'],np.arange(z['resilience'].shape[0])):
        raise ValueError('Frozen joint draw IDs are ambiguous')
    d=validate_saved_reference(d,z['resilience'],folds)
    # Expect exactly the approved complete design, not only the estimable subset.
    if len(d)!=704 or d.AnimalID.nunique()!=45 or len(d[KEYS].drop_duplicates())!=176:
        raise ValueError('Reference design is not the frozen 45-animal/176-domain-region/704-protocol design')
    if d.AnimalID.str.contains(r'Control_ZT3_250401|Epileptic_ZT8_240515').any():
        raise ValueError('Excluded animal in reference input')
    B=z['resilience'].shape[0]
    if B!=20000:raise ValueError('Expected the complete saved 20,000 reference draws')
    eq=equal100_vulnerability(d,z['resilience'])
    ext=train_extension_residual(d,z['resilience'])
    mixed=pd.read_csv(files['animal_vulnerability_slopes.csv'],dtype={'AnimalID':str})
    if not np.array_equal(z['vulnerability_row_id'],np.arange(len(mixed))):
        raise ValueError('Frozen mixed vulnerability draw IDs differ from table')
    comparison=mixed_equal_comparison(eq,mixed,z['vulnerability'])
    counts=np.load(files['healthy_animal_bootstrap_counts.npz'])
    schedule=json.loads(files['healthy_animal_bootstrap_schedule.json'].read_text())
    healthy={(r['Domain'],r['ZT']):(r['AnimalIDs'],counts[r['ArrayKey']]) for r in schedule}
    groups,group_draws,targets=group_inference([eq,ext,comparison],d,healthy,seed=a.seed)
    a.output.mkdir(parents=True,exist_ok=True)
    outputs=[('equal100_vulnerability',eq),('train_extension_recovery_residual',ext),
             ('matched_mixed_equal100_vulnerability',comparison)]
    for name,r in outputs:
        r.animals['AddendumRunID']=a.run_id or a.output.parent.name
        r.animals.to_csv(a.output/(name+'.csv'),index=False)
    groups['AddendumRunID']=a.run_id or a.output.parent.name
    groups.to_csv(a.output/'protocol_reference_group_contrasts.csv',index=False)
    np.savez_compressed(a.output/'protocol_family_reference_draws.npz',
        equal100_vulnerability=eq.draws,train_extension_recovery_residual=ext.draws,
        mixed_minus_equal100_vulnerability=comparison.draws,group_contrasts=group_draws,
        animal_row_id=np.arange(len(eq.animals)),group_row_id=np.arange(len(groups)),
        bootstrap_draw_id=z['bootstrap_draw_id'])
    arrays={};labels=[]
    for i,(key,(ids,c)) in enumerate(targets.items()):
        arrays[f'counts_{i}']=c
        labels.append(dict(ArrayKey=f'counts_{i}',Domain=key[0],ZT=int(key[1]),Condition=key[2],AnimalIDs=ids,
                           Source='FROZEN_R9_SHARED_HEALTHY_COUNTS' if key[2]=='Control' else 'INDEPENDENT_TARGET_ANIMAL_COUNTS_SHARED_ALL_ENDPOINTS'))
    np.savez_compressed(a.output/'target_animal_counts.npz',**arrays)
    (a.output/'target_animal_schedule.json').write_text(json.dumps(labels,indent=2))
    samples=[]
    for name,r in outputs:
        for key,q in r.animals.groupby(['Domain','Condition','ZT','Region'],sort=True):
            samples.append(dict(zip(['Domain','Condition','ZT','Region'],key),Metric=q.Metric.iloc[0],
               Family=q.Family.iloc[0],NAnimalsInDesign=len(q),NEligible=int(q.Eligible.sum()),
               MissingStatusCountsJSON=json.dumps(q.loc[~q.Eligible,'MissingReason'].value_counts().to_dict()),
               NEligibleWith30s=int((q.Eligible&q.get('MixedIncludes30s',False)).sum()) if 'MixedIncludes30s' in q else np.nan))
    pd.DataFrame(samples).to_csv(a.output/'protocol_reference_actual_sample_sizes.csv',index=False)
    manifest=[dict(Input=str(p.resolve()),SHA256=sha(p),Bytes=p.stat().st_size) for p in files.values()]
    pd.DataFrame(manifest).to_csv(a.output/'FROZEN_REFERENCE_INPUT_SHA256.csv',index=False)
    summary=dict(Status='EXECUTED_SAVED_REFERENCE_DRAWS_ONLY',RunID=a.run_id or a.output.parent.name,
        Animals=int(d.AnimalID.nunique()),RowsPerEndpoint=len(eq.animals),SavedDraws=B,
        Seed=a.seed,ReferenceRefitted=False,RawRecordingsRead=False,PhysicalCalibrationCertified=False,
        Equal100EligibleByDomain=eq.animals.groupby('Domain').Eligible.sum().to_dict(),
        TrainExtensionEligibleByDomain=ext.animals.groupby('Domain').Eligible.sum().to_dict(),
        MatchedScopeEligibleByDomain=comparison.animals.groupby('Domain').Eligible.sum().to_dict(),
        Groups=len(groups),GroupStatus=groups.InferenceStatus.value_counts().to_dict(),
        LowValidRefitIntervalCount=int((groups.CI95Low.notna()&groups.BootstrapValidFraction.lt(.8)).sum()),
        Qualification='Exploratory design-motivated addendum declared before inference; conditional valid-refit intervals; no P values; no change to frozen R9')
    (a.output/'STATUS.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
