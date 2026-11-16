#!/usr/bin/env python3
"""Calculate only the equal-pulse addendum from frozen R9 numerical tables."""
from __future__ import annotations
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import shutil
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0, str(BASE/'src'))
from kbuffer_full.equal_pulse_r9a import calculate_equal100, FAMILY


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    plan = args.output.parent/'DECLARED_ANALYSIS_PLAN.json'
    if not plan.is_file(): raise ValueError('Declared analysis plan must precede calculations')
    declared = json.loads(plan.read_text())
    if declared.get('PhysicalCertification', False): raise ValueError('No physical certification is authorized')
    if args.output.exists(): raise FileExistsError(f'Never overwrite addendum output: {args.output}')
    paths = {name: args.input/(name+'.csv') for name in
             ['joint_challenge_protocols', 'per_trial_metric_eligibility', 'animal_challenge_fits']}
    before = {name: sha(path) for name, path in paths.items()}
    tables = {name: pd.read_csv(path, dtype={'DateCode': str, 'RepeatIDsUsed': str}, low_memory=False)
              for name, path in paths.items()}
    groups = tables['animal_challenge_fits'][['Domain', 'Condition', 'ZT', 'DateCode', 'AnimalID', 'Region']].drop_duplicates()
    if len(groups) != 176 or groups.AnimalID.nunique() != 45:
        raise ValueError('Expected frozen 45-animal, 88-region, two-domain input')
    if len(tables['animal_challenge_fits']) != 176*6: raise ValueError('Expected 176 x 6 model records')
    started = datetime.datetime.now(datetime.timezone.utc).isoformat()
    outputs = calculate_equal100(tables['joint_challenge_protocols'],
                                 tables['per_trial_metric_eligibility'], tables['animal_challenge_fits'])
    if len(outputs['animal_equal100_challenge_fits']) != 176*6: raise AssertionError('Incomplete equal100 model grid')
    if len(outputs['challenge_metric_long']) != 176*8: raise AssertionError('Incomplete equal100 trait grid')
    for name, path in paths.items():
        if sha(path) != before[name]: raise AssertionError(f'Frozen input changed: {path}')
    args.output.mkdir(parents=False)
    runid = args.output.parent.name
    output_rows = []
    for name, table in outputs.items():
        table['RunID'] = runid; table['PhysicalAdmission'] = False
        path = args.output/(name+'.csv'); table.to_csv(path, index=False)
        output_rows.append({'Table': name, 'Rows': len(table), 'Path': str(path.resolve()), 'SHA256': sha(path)})
    fits = outputs['animal_equal100_challenge_fits']
    summary = fits.groupby(['Domain', 'Model', 'FitStatus'], dropna=False).size().rename('NAnimalRegionFits').reset_index()
    summary.to_csv(args.output/'fit_status_counts.csv', index=False)
    long = outputs['challenge_metric_long']
    ns = long.groupby(['Domain', 'Condition', 'ZT', 'Region', 'Metric'], dropna=False).agg(
        NAnimalSlots=('AnimalID', 'nunique'), NEligibleAnimals=('Eligible', 'sum')).reset_index()
    ns.to_csv(args.output/'actual_per_metric_sample_sizes.csv', index=False)
    source_paths = [Path(__file__), BASE/'src/kbuffer_full/equal_pulse_r9a.py',
                    BASE/'src/kbuffer_full/challenge_slopes.py', BASE/'src/kbuffer_full/population_analysis_r9.py',
                    BASE/'src/kbuffer_full/population_inference_r9.py',
                    ROOT/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_equal_pulse_r9a.py', plan]
    evidence = args.output/'executed_sources'; evidence.mkdir()
    source_records = []
    for source in source_paths:
        target = evidence/source.name; shutil.copyfile(source, target)
        source_records.append({'Source': str(source.resolve()), 'Snapshot': str(target.resolve()), 'SHA256': sha(source)})
    manifest = {'RunID': runid, 'ProtocolFamily': FAMILY, 'Command': [sys.executable, *sys.argv],
                'StartedUTC': started, 'FinishedUTC': datetime.datetime.now(datetime.timezone.utc).isoformat(),
                'InputFiles': [{'Table': k, 'Path': str(v.resolve()), 'SHA256': before[k]} for k, v in paths.items()],
                'SourceFiles': source_records, 'Outputs': output_rows,
                'InputAuthority': 'FROZEN_R9_05_CORRECTED_DATABASE', 'NoRawIO': True,
                'PopulationInferenceExecuted': False, 'PhysicalCalibrationCertified': False,
                'Estimator': 'UNCHANGED_CHALLENGE_SLOPES_CENTERED_LOG_INTERCEPT_OLS',
                'Equal100RequiredProtocols': ['2.5Hz_40s', '5Hz_20s', '10Hz_10s'],
                'PulseCountInterpretation': 'EQUAL_PULSE_COUNT_DOES_NOT_ESTABLISH_EQUAL_NEURONAL_ACTIVATION_OR_RELEASE'}
    (args.output/'CALCULATION_MANIFEST.json').write_text(json.dumps(manifest, indent=2)+'\n')
    print(summary.to_string(index=False))
    print(json.dumps({'Output': str(args.output.resolve()), 'Tables': output_rows,
                      'PopulationInferenceExecuted': False}, indent=2))


if __name__ == '__main__': main()
