import unittest
from kbuffer_full.protocols import parse_standard_wave_name, WaveKey

class ProtocolParsingTests(unittest.TestCase):
    def test_raw_variants(self):
        self.assertEqual(parse_standard_wave_name('DH_2_5Hz40_1_K'), WaveKey('VoltagePXP','DH','2.5Hz_40s',1))
        self.assertEqual(parse_standard_wave_name('VH_10Hz30s_2_K'), WaveKey('VoltagePXP','VH','10Hz_30s',2))
        self.assertEqual(parse_standard_wave_name('DH_100Hz_1_K'), WaveKey('VoltagePXP','DH','100Hz_1s',1))
    def test_calibrated_variants(self):
        self.assertEqual(parse_standard_wave_name('K_DH_10Hz10s_1'), WaveKey('ExactHistoricalK','DH','10Hz_10s',1))
        self.assertEqual(parse_standard_wave_name('K_VH_2_5Hz40_2'), WaveKey('ExactHistoricalK','VH','2.5Hz_40s',2))
    def test_excludes_fit_and_average(self):
        self.assertIsNone(parse_standard_wave_name('fit_K_DH_10Hz30s_1'))
        self.assertIsNone(parse_standard_wave_name('240213_DH_10Hz30s_av'))

if __name__=='__main__': unittest.main()
