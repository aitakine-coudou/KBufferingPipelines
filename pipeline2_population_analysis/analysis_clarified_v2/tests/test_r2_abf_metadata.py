"""ABF audit adapter contracts, synthetic metadata; no waveform extraction."""
from pathlib import Path
from types import SimpleNamespace
import sys
import tempfile
import unittest
from unittest.mock import patch

import pyabf

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import audit_abf_sources as audit

class ABFMetadataContracts(unittest.TestCase):
    def test_metadata_delegates_to_installed_reader_without_waveform_loading(self):
        metadata=SimpleNamespace(abfVersionString='2.0.0.0',dataRate=1000,channelCount=2,
                                 adcNames=['LFP1','K_raw'],adcUnits=['uV','mV'],
                                 tagTimesSec=[1.25,61.5],tagComments=['VH 10 Hz train','wash'],dataLengthSec=120.)
        with tempfile.TemporaryDirectory() as td:
            source=Path(td)/'synthetic.abf';source.write_bytes(b'SYNTHETIC METADATA PLACEHOLDER')
            with patch.object(pyabf,'ABF',return_value=metadata) as reader:
                result=audit.read_meta(source)
            reader.assert_called_once_with(source,loadData=False,cacheStimulusFiles=False)
        self.assertEqual(result['SamplingPerChannel_Hz'],1000)
        self.assertEqual(result['Channels'],'LFP1;K_raw')
        self.assertEqual(result['ChannelUnits'],'uV;mV')
        self.assertEqual(result['Tags'],'1.250:VH 10 Hz train; 61.500:wash')
        self.assertEqual(result['Duration_s'],120.)
        self.assertEqual(audit.classify(result),'CONTINUOUS_EXPERIMENT')
        self.assertEqual(result['MetadataReader'],'pyabf')

    def test_experiment_context_tags_remain_distinct_from_concentration_tags(self):
        self.assertEqual(audit.classify({'Tags':'3.584:ZT15, SE, 29 g, VH, K2 made April 10; 116.864:cond; 3874.560:Barium Added'}),'CONTINUOUS_EXPERIMENT')
        self.assertEqual(audit.classify({'Tags':'53.504:K2, made April 10, 10mM; 108.928:5 mM KCl'}),'CALIBRATION')

    def test_reader_failure_is_not_reported_as_successful_empty_metadata(self):
        with tempfile.TemporaryDirectory() as td:
            source=Path(td)/'synthetic.abf';source.write_bytes(b'SYNTHETIC METADATA PLACEHOLDER')
            with patch.object(pyabf,'ABF',side_effect=ValueError('invalid header')):
                with self.assertRaisesRegex(ValueError,'invalid header'):
                    audit.read_meta(source)

if __name__=='__main__':unittest.main(verbosity=2)
