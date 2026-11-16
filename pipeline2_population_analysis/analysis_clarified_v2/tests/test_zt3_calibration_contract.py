"""Synthetic, per-recording physical admission and faithful nonlinear transfer."""
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.calibration_contract import (
    CalibrationContractError, apply_contract, evaluate_expression, sha256_file,
    validate_contract, select_contract,
)


class CalibrationContractTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.source = Path(self.tmp.name) / 'recording.dat'
        self.calibration = Path(self.tmp.name) / 'standards.abf'
        self.evidence = Path(self.tmp.name) / 'validation.json'
        self.source.write_bytes(b'synthetic recording')
        self.calibration.write_bytes(b'synthetic standard recording')
        self.evidence.write_text('{"scope":"synthetic unit test"}')
        self.row = dict(AnimalID='Control_ZT3_230926', Region='VH', ProtocolID='10Hz_30s',
                        Repeat=1, DATFile=str(self.source), KChannel=1, Units='V')
        self.contract = dict(ContractID='synthetic_sensor_session_1',
            Status='SENSOR_CALIBRATION_VALIDATED', **self.row,
            SourceFile=str(self.source), SourceSHA256=sha256_file(self.source),
            CalibrationSourceFile=str(self.calibration), CalibrationSHA256=sha256_file(self.calibration),
            ValidationEvidenceFile=str(self.evidence), ValidationEvidenceSHA256=sha256_file(self.evidence),
            SensorID='synthetic K2', SessionID='synthetic 230926', Channel=1,
            RawUnits='V', CalibrationInputUnits='V', ConcentrationUnits='mM',
            Expression='4.46*exp(1000*V/142)-1.11', InputGain=2., InputOffset=.1,
            VoltageCoordinate='ABSOLUTE_ACQUISITION', StandardsDefinition='TOTAL_K_mM',
            SensorSessionValidated=True, StandardsValidated=True, ChannelValidated=True,
            GainValidated=True, ZeroReferenceValidated=True, CalibrationFitValidated=True,
            ValidationMethod='Synthetic deterministic known mapping',
            CalibrationValidationError=.001, CalibrationUncertaintyDescription='synthetic only')

    def test_full_expression_preserves_inner_multiplier_and_offset(self):
        v=np.array([0., .01, .02])
        np.testing.assert_allclose(evaluate_expression('4.46*exp(1000*(V-.01)/142)-1.11',v),
                                   4.46*np.exp(1000*(v-.01)/142)-1.11)
        with self.assertRaises(CalibrationContractError):
            evaluate_expression('__import__("os").system("false")',v)

    def test_validated_individual_contract_allows_nonlinear_transfer(self):
        validate_contract(self.contract, self.row)
        raw=np.array([.02,.03,.04])
        result=apply_contract(raw,self.contract,raw_baseline=.02)
        expected=4.46*np.exp(1000*(2*raw+.1)/142)-1.11
        np.testing.assert_allclose(result['concentration'],expected)
        np.testing.assert_allclose(result['delta_concentration'],expected-expected[0])
        wrong=4.46*np.exp(1000*(2*(raw-.02))/.142/1000)-4.46
        self.assertFalse(np.allclose(result['delta_concentration'],wrong))

    def test_historical_reproduction_does_not_confer_physical_status(self):
        for status in ['HISTORICAL_PROCESSING_REPRODUCED','UNRESOLVED','CONFLICTING']:
            with self.subTest(status=status), self.assertRaises(CalibrationContractError):
                validate_contract({**self.contract,'Status':status},self.row)

    def test_unknown_and_false_evidence_never_count_as_validated(self):
        for value in [None,False,'True','False',float('nan')]:
            with self.subTest(value=value), self.assertRaises(CalibrationContractError):
                validate_contract({**self.contract,'ZeroReferenceValidated':value},self.row)

    def test_exact_recording_scope_and_hashes_are_required(self):
        for key,value in [('SensorID',''),('StandardsDefinition','UNKNOWN'),('InputGain',float('nan')),
                          ('Region','DH'),('ProtocolID','*'),('Channel',0),('SourceSHA256','0'*64)]:
            with self.subTest(key=key), self.assertRaises(CalibrationContractError):
                validate_contract({**self.contract,key:value},self.row)
        self.source.write_bytes(b'changed')
        with self.assertRaises(CalibrationContractError):
            validate_contract(self.contract,self.row)

    def test_missing_ambiguous_or_other_recording_contracts_do_not_match(self):
        self.assertIsNone(select_contract([],self.row))
        self.assertIsNone(select_contract([{**self.contract,'Region':'DH'}],self.row))
        self.assertEqual(select_contract([self.contract],self.row)['ContractID'],self.contract['ContractID'])
        with self.assertRaises(CalibrationContractError):
            select_contract([self.contract,self.contract],self.row)


if __name__ == '__main__':
    unittest.main()
