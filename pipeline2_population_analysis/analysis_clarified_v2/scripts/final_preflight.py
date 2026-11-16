#!/usr/bin/env python3
"""Fail-closed validation before the 20,000-bootstrap final analysis."""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sys

# Shared admission contract in the complementary base engine.
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.ingress import admit_rows, authority, validate_manifest
import numpy as np
import pandas as pd
from reconcile_sources import aggregate, calibration_eligible, coverage, measurement_eligible, source_channel_eligible

EXPECTED={('Control',3):7,('Control',8):8,('Control',15):6,('Epileptic',3):6,('Epileptic',8):8,('Epileptic',15):10}
PRIMARY={'2.5Hz_40s','5Hz_20s','10Hz_10s','10Hz_30s'}

def check(cond:bool,code:str,detail:str,rows:list[dict]):
    rows.append({'Passed':bool(cond),'Code':code,'Detail':detail,'Status':'PASS' if cond else 'FAIL'})


def same_contract(supplied:pd.DataFrame, actual:pd.DataFrame, columns:list[str])->bool:
    """CSV-safe exact key/count/flag comparison, independent of row ordering."""
    if not set(columns).issubset(supplied) or not set(columns).issubset(actual):
        return False
    left=supplied[columns].fillna('').astype(str).sort_values(columns).reset_index(drop=True)
    right=actual[columns].fillna('').astype(str).sort_values(columns).reset_index(drop=True)
    return left.equals(right)


def main()->int:
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--manifest',type=Path,required=True);ap.add_argument('--reconciled',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    m=validate_manifest(pd.read_csv(args.manifest,dtype={'DateCode':str}))
    tr=pd.read_csv(args.reconciled/'all_trace_features.csv',dtype={'DateCode':str});pr=pd.read_csv(args.reconciled/'all_protocol_features.csv',dtype={'DateCode':str});cov=pd.read_csv(args.reconciled/'protocol_coverage_and_robustness_eligibility.csv',dtype={'DateCode':str})
    tr=admit_rows(tr, manifest=m)
    pr=admit_rows(pr, kind="protocol", manifest=m)
    cov=admit_rows(cov, kind="coverage", manifest=m)
    rows=[]
    counts=m[m.Include].groupby(['Condition','ZT']).size().to_dict();check(counts==EXPECTED,'COHORT_COUNTS',f'expected={EXPECTED}; actual={counts}',rows)
    check(int(((m.Condition=='Control')&(m.ZT==3)&(m.DateCode=='250401')&m.Include).sum())==0,'EXCLUDE_250401','Control ZT3 250401 excluded because absent from final Kabeer ledger',rows)
    check(int(((m.Condition=='Epileptic')&(m.ZT==8)&(m.DateCode=='240515')&m.Include).sum())==0,'EXCLUDE_240515','Epileptic ZT8 240515 fully excluded',rows)
    for d in ['240430','240502']:
        check(int(((m.Condition=='Control')&(m.ZT==3)&(m.DateCode==d)&m.Include).sum())==1,f'INCLUDE_{d}',f'Control ZT3 {d} included',rows)
    approved=m.AnimalID.map(authority().set_index('AnimalID').AuthoritativePXPFilename)
    names={name:m.get(name,pd.Series('',index=m.index)).fillna('').astype(str).str.strip() for name in ['FinalPXP','PXPOverride','SelectedPXP']}
    selected=names['FinalPXP'].mask(names['FinalPXP'].eq(''),names['PXPOverride'])
    selected=selected.mask(selected.eq(''),names['SelectedPXP'])
    source_ok=selected.eq(approved)
    for name in ['FinalPXP','PXPOverride']:
        source_ok &= names[name].eq('') | names[name].eq(approved)
    unresolved=m[m.Include & ~source_ok]
    check(unresolved.empty,'PXP_AMBIGUITIES',f'authoritative source conflicts/unresolved rows={len(unresolved)}; stale scanner ambiguity alone is not authoritative',rows)
    check(not pr.ProtocolID.eq('100Hz_1s').any(),'PRIMARY_100HZ_EXCLUDED','100 Hz absent from primary K input',rows)
    check(set(pr.ProtocolID.dropna().unique()).issubset(PRIMARY),'PRIMARY_PROTOCOL_SET',f'found={sorted(pr.ProtocolID.dropna().unique())}',rows)
    check(bool((pr.TechnicalRepeatCount>=1).all()),'ONE_TRIAL_ALLOWED','every animal-protocol aggregate has at least one usable trial',rows)
    unit_ok=tr.Units.eq(tr.Domain.map({'VoltagePXP':'V','ExactHistoricalK':'mM'}))
    protocol_units=pr.Units.eq(pr.Domain.map({'VoltagePXP':'V','ExactHistoricalK':'mM'}))
    check(bool(unit_ok.all() and protocol_units.all()),'DOMAIN_UNITS','Raw voltage and validated concentration domains remain separate',rows)
    usable=tr.ExtensionUsable & tr.StrictEvokedSelected
    invalid_channel=tr[usable & ~source_channel_eligible(tr)]
    check(invalid_channel.empty and bool(source_channel_eligible(pr).all()),'SOURCE_CHANNEL_VALIDITY',f'claimed usable DAT rows without explicit channel validation={len(invalid_channel)}',rows)
    invalid_cal=tr[usable & ~calibration_eligible(tr)]
    invalid_measurement=tr[usable & ~measurement_eligible(tr)]
    check(invalid_cal.empty and bool(calibration_eligible(pr).all()),'CALIBRATION_VALIDITY',f'claimed usable concentration rows without validated source calibration={len(invalid_cal)}',rows)
    check(invalid_measurement.empty,'PRIMARY_MEASUREMENT_VALIDITY',f'claimed usable rows lacking finite positive primary landmarks={len(invalid_measurement)}',rows)
    accepted=tr.loc[measurement_eligible(tr)].copy()
    recomputed_protocol=aggregate(accepted)
    protocol_columns=['Condition','ZT','DateCode','AnimalID','Region','Domain','ProtocolID','TechnicalRepeatCount']
    check(same_contract(pr,recomputed_protocol,protocol_columns),'PROTOCOL_TRACE_CONSISTENCY','Protocol identities/counts independently reconstructed from accepted traces',rows)
    # Validate supplied protocol regions, then use trace-derived coverage for all gates.
    coverage(pr,m)
    actual=coverage(recomputed_protocol,m)
    coverage_columns=['Condition','ZT','DateCode','AnimalID','Region','Domain','ProtocolsAvailable','NPrimaryProtocols','MissingPrimaryProtocols','Primary10Hz30Available','RobustnessEligible','RobustnessMinimum']
    check(same_contract(cov,actual,coverage_columns),'COVERAGE_RECOMPUTED',f'expected exact animal-region-domain cells={len(actual)}; supplied={len(cov)}',rows)
    actual.to_csv(args.output/'RECOMPUTED_COVERAGE.csv',index=False)
    bad_primary=actual[~actual.Primary10Hz30Available]
    bad_rob=actual[~actual.RobustnessEligible]
    check(bad_primary.empty,'PRIMARY_10HZ30_COVERAGE',f'missing expected animal-regions={len(bad_primary)}',rows)
    check(bad_rob.empty,'ROBUSTNESS_MIN_3_PROTOCOLS',f'ineligible expected animal-regions={len(bad_rob)}',rows)
    # No 2.5-Hz imputation/mandatory recovery. Relative-load slope status is separate.
    q2=actual[(actual.AnimalID=='Epileptic_ZT15_250424')&(actual.Region=='VH')&(actual.Domain=='ExactHistoricalK')]
    check(len(q2)==1 and bool(q2.RobustnessEligible.all()),'250424_CALIBRATED_MIN3',f'validated primary protocol count={q2.NPrimaryProtocols.tolist()}; slope={q2.SlopeStatus.tolist()}',rows)
    slopes=actual[~actual.SlopeEstimable]
    rows.append({'Passed':True,'Code':'ROBUSTNESS_SLOPE_ESTIMABILITY','Status':'WARNING' if len(slopes) else 'PASS','Detail':f'coverage is distinct from relative-load slope; non-estimable animal-region-domains={len(slopes)}; no alternate estimator or imputation'})
    # Noise annotations alone never exclude an animal; incomplete measurement
    # evidence cannot be converted into a passing sensitivity result.
    noisy=tr[tr.DateCode.isin(['230925','250505','250506']) & usable]
    stability=noisy.get('SmoothingStabilityPassed',pd.Series(pd.NA,index=noisy.index,dtype='boolean'))
    evidence=stability.notna() & measurement_eligible(noisy)
    for name in ['SmoothingPeakRelativeDifference','SmoothingAbsDeltaLogEF','SmoothingRiseRelativeDifference','SmoothingDecayRelativeDifference']:
        evidence &= np.isfinite(pd.to_numeric(noisy.get(name,pd.Series(np.nan,index=noisy.index)),errors='coerce'))
    missing=noisy.loc[~evidence]
    unstable=noisy.loc[evidence & stability.eq(False).fillna(False)]
    check(missing.empty,'SMOOTHING_EVIDENCE',f'selected noisy rows with absent/nonfinite sensitivity or required primary landmarks={len(missing)}',rows)
    rows.append({'Passed':missing.empty,'Code':'SMOOTHING_STABILITY','Status':'FAIL' if len(missing) else 'WARNING' if len(unstable) else 'PASS','Detail':f'instability is nonblocking with valid measurement evidence; unstable={len(unstable)}; missing/invalid={len(missing)}'})
    l=m[(m.Condition=='Epileptic')&(m.ZT==8)&(m.DateCode=='250506')]
    check(len(l)==1 and 'oriens' in str(l.iloc[0].RecordingLayer).lower(),'250506_LAYER_METADATA','VH stratum-oriens metadata retained; this is not execution of sensitivity analysis',rows)
    check(len(m[(m.Condition=='Epileptic')&(m.ZT==8)&(m.DateCode=='250415')&m.Include])==1,'250415_INCLUDED','no-notebook animal included; this is not execution of leave-one-animal-out sensitivity',rows)

    table=pd.DataFrame(rows);table.to_csv(args.output/'FINAL_PREFLIGHT_CHECKS.csv',index=False)
    bad=table[~table.Passed]
    pd.concat([bad_primary.assign(Gate='PRIMARY_10HZ30'),bad_rob.assign(Gate='ROBUSTNESS_MIN3'),invalid_measurement.assign(Gate='PRIMARY_MEASUREMENT'),missing.assign(Gate='SMOOTHING_EVIDENCE')],ignore_index=True,sort=False).to_csv(args.output/'AUTOMATED_GATE_FAILURES.csv',index=False)
    status={'Status':'GO' if bad.empty else 'NO_GO','Checks':len(table),'Passed':int(table.Passed.sum()),'Failed':int((~table.Passed).sum()),'Warnings':int(table.Status.eq('WARNING').sum()),'NonEstimableRobustnessCells':len(slopes),'HumanClarificationsRemaining':None,'AutomatedFailures':bad.Code.tolist()}
    (args.output/'FINAL_PREFLIGHT_STATUS.json').write_text(json.dumps(status,indent=2),encoding='utf-8');print(json.dumps(status,indent=2));return 0 if bad.empty else 2
if __name__=='__main__':raise SystemExit(main())
