#!/usr/bin/env python3
"""Scoped evidence recovery; does not infer physical validation from filenames.

ABF reads are metadata-only. RLT text recovery preserves byte offsets but does
not purport to decode the binary numerical table. Missing physical evidence is
reported individually for each recording and animal-region calibration chain.
"""
from pathlib import Path
import argparse, json, re, sys
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.scoped_zt3 import validate_scope
from kbuffer_full.calibration_contract import sha256_file
from audit_abf_sources import read_meta, classify


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--extraction', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    source = validate_scope(pd.read_csv(args.extraction / 'trace_features.csv', dtype={'DateCode': str}))
    history = pd.read_csv(args.extraction / 'historical_processing_audit.csv', dtype={'DateCode': str})
    folders = {a: Path(g.PXPFile.iloc[0]).parent for a, g in source.groupby('AnimalID')}
    abfs = []; rlts = []; zeroing = []
    for animal, folder in folders.items():
        for path in sorted(folder.rglob('*.abf')):
            try:
                meta = read_meta(path)
                role = classify(meta)
                # Full content hashes for calibration candidates only; continuous
                # physiology is not read or hashed by this metadata audit.
                abfs.append(dict(AnimalID=animal, Path=str(path), **meta, Role=role,
                                 CalibrationFileSHA256=sha256_file(path) if role == 'CALIBRATION' else '',
                                 MetadataStatus='READ', PhysicalValidation='NOT_ESTABLISHED'))
            except Exception as exc:
                abfs.append(dict(AnimalID=animal, Path=str(path), MetadataStatus='FAILED', Error=str(exc)))
        for path in sorted(folder.rglob('*.rlt')):
            data = path.read_bytes()
            if not data.startswith(b'RLT '): raise ValueError(f'Unexpected RLT signature: {path}')
            strings = [{'ByteOffset': m.start(), 'Text': m.group().decode('ascii')}
                       for m in re.finditer(rb'[\x20-\x7e\t]{5,}', data)]
            target = args.output / f'{animal}_{path.stem}_strings.json'
            target.write_text(json.dumps(strings, indent=2))
            rlts.append(dict(AnimalID=animal, Path=str(path), SHA256=sha256_file(path),
                             Bytes=len(data), RecoveredTextFragments=len(strings),
                             RecoveryStatus='PARTIAL_TEXT_ONLY_BINARY_NUMERICAL_TABLE_NOT_DECODED',
                             TextEvidenceFile=str(target), FitParametersValidated=False))
        h = (args.extraction / animal / 'pxp_history.txt').read_text()
        for number, line in enumerate(h.splitlines(), 1):
            if re.search(r'\s[-+]\s*=|\bzero|\bbaseline', line, re.I):
                zeroing.append(dict(AnimalID=animal, HistoryLine=number, Text=line.strip(),
                                    EvidenceRole='RECORDED_OPERATION_NOT_ACQUISITION_ORIGIN_CERTIFICATION'))
    abf = pd.DataFrame(abfs); rlt = pd.DataFrame(rlts)
    abf.to_csv(args.output / 'abf_metadata.csv', index=False)
    rlt.to_csv(args.output / 'rlt_recovery.csv', index=False)
    pd.DataFrame(zeroing).to_csv(args.output / 'history_zeroing_evidence.csv', index=False)
    decisions = []; trace_decisions = []
    for (animal, region), g in source.groupby(['AnimalID', 'Region']):
        notebook = (args.extraction / animal / 'notebook.txt').read_text()
        sensor = [line.strip() for line in notebook.splitlines() if re.search(r'K\s*(?:sensor|electrode)', line, re.I)]
        cal = abf[(abf.AnimalID == animal) & abf.Role.eq('CALIBRATION')]
        provenance = 'SAME_ANIMAL_FOLDER_CANDIDATES_NOT_VALIDATED_MAPPING'
        if animal == 'Control_ZT3_230925':
            cal = abf[(abf.AnimalID == 'Control_ZT3_230926') & abf.Role.eq('CALIBRATION')]
            provenance = 'AUTHOR_CONFIRMED_SHARED_230926_CALIBRATION_CANDIDATES'
        hist = history[history.AnimalID.eq(animal) & history.Region.eq(region)]
        reproduced_keys = set(zip(hist.loc[hist.CalibrationState.eq('HISTORICAL_PROCESSING_REPRODUCED'), 'ProtocolID'],
                                  hist.loc[hist.CalibrationState.eq('HISTORICAL_PROCESSING_REPRODUCED'), 'Repeat']))
        for row in g.to_dict('records'):
            match = (row['ProtocolID'], row['Repeat']) in reproduced_keys
            trace_decisions.append({k: row[k] for k in ['Condition', 'ZT', 'AnimalID', 'DateCode', 'Region', 'ProtocolID', 'Repeat']} |
                                   dict(VoltageSourceVerified=row['SourceVerified'], HistoricalProcessingReproduced=match,
                                        PhysicalCalibrationStatus='UNRESOLVED', ValidatedConcentrationEligible=False,
                                        Reason='NO_VALIDATED_STANDARDS_GAIN_ZERO_REFERENCE_CHAIN_FOR_THIS_RECORDING'))
        decisions.append(dict(AnimalID=animal, DateCode=g.DateCode.iloc[0], Region=region,
            SensorNotebookEvidence=' | '.join(sensor), RawVoltageState='RECORDED_PXP_SOURCE_VERIFIED',
            CandidateCalibrationABFs=';'.join(cal.Path), CalibrationCandidateCount=len(cal),
            CandidateProvenance=provenance, CandidateStandardTags=' | '.join(cal.Tags.astype(str)),
            PrimaryTraceCount=len(g), HistoricalReproducedTraceCount=sum((p, r) in reproduced_keys for p, r in zip(g.ProtocolID, g.Repeat)),
            HistoricalCandidateExpressionCount=len(hist), ZeroingOperationCount=sum(z['AnimalID'] == animal for z in zeroing),
            SensorToSpecificCalibrationSegment='UNRESOLVED', StandardsTotalVsAdded='UNRESOLVED',
            AcquisitionToPXPVoltageGain='UNRESOLVED', AcquisitionToEquationZeroReference='UNRESOLVED',
            FitUncertainty='NOT_VALIDATED', PhysicalCalibrationStatus='UNRESOLVED',
            ValidatedConcentrationEligible=False,
            RequiredEvidence='Map notebook sensor to standard segments and total K; establish channel/gain/zero coordinate; validate fit residuals and uncertainty',
            Boundary='Historical formula reproduction is a separate, weaker evidence state'))
    pd.DataFrame(decisions).to_csv(args.output / 'calibration_chain_decisions.csv', index=False)
    pd.DataFrame(trace_decisions).to_csv(args.output / 'calibration_recording_decisions.csv', index=False)
    summary = dict(AnimalRegionChains=len(decisions), RecordingDecisions=len(trace_decisions),
                   HistoricalReproducedRecordings=sum(r['HistoricalProcessingReproduced'] for r in trace_decisions),
                   PhysicallyValidatedChains=0, ConcentrationStatus='NO_REAL_CHAIN_YET_MEETS_PHYSICAL_EVIDENCE_CONTRACT',
                   ImplementationStatus='PER_RECORDING_ADMISSION_IMPLEMENTED_AND_SYNTHETICALLY_TESTED',
                   RLTRecovery='PARTIAL_TEXT_RECOVERED_NUMERICAL_DECODING_PENDING',
                   MissingEvidenceIsNotFailedCalibration=True, ZT15Used=False)
    (args.output / 'STATUS.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__': main()
