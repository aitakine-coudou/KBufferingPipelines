#!/usr/bin/env python3
"""Read-only protocol-scope audit; never extracts or reprocesses recordings."""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd

EQUAL = ('2.5Hz_40s', '5Hz_20s', '10Hz_10s')
ALL = EQUAL + ('10Hz_30s',)


def equal100_slope(observations):
    """Independent centered-log OLS check, requiring exactly three identities."""
    d = pd.DataFrame(observations)
    if d.empty or d.ProtocolID.duplicated().any():
        return np.nan
    d = d[d.ProtocolID.isin(EQUAL)]
    if set(d.ProtocolID) != set(EQUAL) or len(d) != 3:
        return np.nan
    x = pd.to_numeric(d.Predictor, errors='coerce').to_numpy(float)
    y = pd.to_numeric(d.Response, errors='coerce').to_numpy(float)
    if not (np.isfinite(x).all() and np.isfinite(y).all() and (x > 0).all() and (y > 0).all()):
        return np.nan
    x, y = np.log(x), np.log(y)
    x, y = x - x.mean(), y - y.mean()
    if np.dot(x, x) == 0:
        return np.nan
    return float(np.dot(x, y) / np.dot(x, x))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def notebook_paragraphs(path):
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read('word/document.xml'))
    ns = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    lines = []
    for p in root.findall('.//w:p', ns):
        text = ''
        for node in p.iter():
            if node.tag == '{' + ns['w'] + '}t':
                text += node.text or ''
            elif node.tag == '{' + ns['w'] + '}br':
                text += '\n'
            elif node.tag == '{' + ns['w'] + '}tab':
                text += ' '
        lines.extend(text.splitlines())
    return lines


def audit(frozen, workspace, output):
    output.mkdir(parents=True, exist_ok=False)
    inputs = []
    fits_path = frozen / '05_corrected_database/animal_challenge_fits.csv'
    metric_path = frozen / '05_corrected_database/animal_protocol_metrics.csv'
    ref_path = frozen / '07_matched_reference/final/protocol_resilience_residuals.csv'
    for path in (fits_path, metric_path, ref_path):
        inputs.append({'Path': str(path.resolve()), 'SHA256': sha256(path), 'Purpose': 'frozen_saved_output'})
    f = pd.read_csv(fits_path)
    rows = []
    for _, r in f.iterrows():
        obs = json.loads(r.ProtocolObservationsJSON) if pd.notna(r.ProtocolObservationsJSON) else []
        slope = equal100_slope(obs)
        loo = json.loads(r.LOOSlopesJSON) if pd.notna(r.LOOSlopesJSON) else []
        old = next((q['Slope'] for q in loo if q['OmittedProtocol'] == '10Hz_30s'), np.nan)
        complete = np.isfinite(slope)
        rows.append({k: r[k] for k in ('Domain', 'Condition', 'ZT', 'AnimalID', 'Region', 'Model')} |
                    {'FrozenNProtocolPoints': r.NProtocolPoints, 'FrozenProtocolsUsed': r.ProtocolsUsed,
                     'Equal100AllThreePresent': complete, 'Equal100IndependentPointSlope': slope,
                     'FrozenLOOOmit300Slope': old,
                     'AbsPointDifference': abs(slope-old) if np.isfinite(slope) and np.isfinite(old) else np.nan,
                     'ReusableEvidence': 'FOUR_POINT_LOO_POINT_ESTIMATE_ONLY' if complete and np.isfinite(old)
                     else 'ALREADY_EQUAL100_THREE_POINT_FIT' if complete and r.NProtocolPoints == 3
                     else 'NO_COMPLETE_EQUAL100_FIT'})
    comparison = pd.DataFrame(rows)
    comparison.to_csv(output / 'FROZEN_EQUAL100_POINT_EVIDENCE.csv', index=False)
    summary = comparison.groupby(['Domain', 'Model']).agg(
        FrozenFits=('Model', 'size'), CompleteEqual100=('Equal100AllThreePresent', 'sum'),
        ReusableLOOPoint=('FrozenLOOOmit300Slope', 'count'), MaxPointDiscrepancy=('AbsPointDifference', 'max')).reset_index()
    summary.to_csv(output / 'FROZEN_CHALLENGE_PROTOCOL_SCOPE.csv', index=False)
    metrics = pd.read_csv(metric_path)
    metrics.groupby(['Domain', 'ProtocolID', 'Metric']).agg(
        ExpectedAnimalRegionSlots=('Value', 'size'), ActualEligibleAnimalRegions=('Eligible', 'sum')).reset_index().to_csv(
            output / 'FROZEN_PROTOCOL_SPECIFIC_ACTUAL_N.csv', index=False)
    # Read only notebook text metadata. No PXP, DAT, ABF, RLT or waveform file is opened.
    cohort_path = workspace / 'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv'
    cohort = pd.read_csv(cohort_path, dtype=str)
    cohort = cohort[cohort.Include.eq('True')]
    settings, inventory = [], []
    pattern = re.compile(r'\b(?:pulse\s*(?:width|duration)|biphasic|monophasic|stimulator)\b|\d\s*[µμu]A\b|\d\s*mA\b|\d\s*[µμu]s\b', re.I)
    for _, animal in cohort.iterrows():
        folder = workspace / 'Kabeer_data' / animal.RelativeFolder
        notebooks = sorted(folder.glob('Notebook*.docx'))
        inventory.append({'AnimalID': animal.AnimalID, 'NotebookCount': len(notebooks),
                          'SettingsEvidenceFound': False})
        for path in notebooks:
            paragraphs = notebook_paragraphs(path)
            inputs.append({'Path': str(path.resolve()), 'SHA256': sha256(path), 'Purpose': 'notebook_pulse_settings_text_only'})
            for i, paragraph in enumerate(paragraphs):
                if pattern.search(paragraph):
                    inventory[-1]['SettingsEvidenceFound'] = True
                    settings.append({'AnimalID': animal.AnimalID, 'Source': str(path.resolve()),
                                     'TextLine': i + 1, 'Text': paragraph,
                                     'Interpretation': 'Recorded setting; map to exact series/protocol before any charge comparison'})
    pd.DataFrame(inventory).to_csv(output / 'NOTEBOOK_METADATA_COVERAGE.csv', index=False)
    pd.DataFrame(settings, columns=['AnimalID', 'Source', 'TextLine', 'Text', 'Interpretation']).to_csv(
        output / 'RECORDED_PULSE_SETTING_EXCERPTS.csv', index=False)
    pd.DataFrame(inputs).to_csv(output / 'INPUT_SHA256.csv', index=False)
    status = {'FrozenChallengeFits': len(f), 'CompleteEqual100PointFits': int(comparison.Equal100AllThreePresent.sum()),
              'FrozenLOOOmit300PointFits': int(comparison.FrozenLOOOmit300Slope.notna().sum()),
              'MaxLOOIndependentPointDifference': float(comparison.AbsPointDifference.max()),
              'CohortAnimals': len(cohort), 'AnimalsWithNotebook': sum(x['NotebookCount'] > 0 for x in inventory),
              'AnimalsWithSettingExcerpt': sum(x['SettingsEvidenceFound'] for x in inventory),
              'Scope': 'READ_ONLY_METADATA_AND_SAVED_TABLES; no new population inference or recording processing',
              'EqualPulseCountDoesNotEstablishEqualChargeActivationOrKRelease': True}
    (output / 'AUDIT_STATUS.json').write_text(json.dumps(status, indent=2) + '\n')
    return status


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--frozen', type=Path, required=True)
    p.add_argument('--workspace', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    print(json.dumps(audit(args.frozen, args.workspace, args.output), indent=2))
