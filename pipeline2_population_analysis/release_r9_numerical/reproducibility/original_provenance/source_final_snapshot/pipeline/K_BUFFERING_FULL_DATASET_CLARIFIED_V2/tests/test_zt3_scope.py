"""ZT3 scope is fixed before QC, reference construction and inference."""
from pathlib import Path
import sys
import unittest
import pandas as pd

BASE = Path(__file__).resolve().parents[3] / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0, str(BASE / 'src'))
try:
    from kbuffer_full.scoped_zt3 import validate_scope, aggregate_metrics
except ImportError:
    validate_scope = aggregate_metrics = None


class ScopeTests(unittest.TestCase):
    def setUp(self):
        self.assertIsNotNone(validate_scope, 'ZT3-specific pre-inference admission is not implemented')

    def fixture(self):
        rows=[]
        for cond, dates in [('Control', ['230925','230926','231002','231003','231010','240430','240502']),
                            ('Epileptic', ['240319','240321','240403','240418','240516','250127'])]:
            for date in dates:
                for region in (['VH'] if date=='240516' else ['DH','VH']):
                    rows.append(dict(Condition=cond, ZT=3, DateCode=date, AnimalID=f'{cond}_ZT3_{date}',
                                     Region=region, Domain='VoltagePXP', Units='V', ProtocolID='10Hz_30s',
                                     Repeat=1, StrictEvokedSelected=True, ExtensionUsable=True,
                                     ExtractionStatus='SUCCESS'))
        return pd.DataFrame(rows)

    def test_exact_scope_and_single_region(self):
        d=validate_scope(self.fixture())
        self.assertEqual((d.AnimalID.nunique(),len(d)),(13,25))

    def test_out_of_scope_is_rejected_not_silently_filtered(self):
        d=self.fixture();d.loc[0,['Condition','ZT','DateCode','AnimalID']]=['Control',8,'240205','Control_ZT8_240205']
        with self.assertRaisesRegex(ValueError,'ZT3'):validate_scope(d)

    def test_wrong_region_exclusion_duplicate_required_flags(self):
        for mutation in ['region','excluded','duplicate','flag']:
            d=self.fixture()
            if mutation=='region':d.loc[d.DateCode.eq('240516'),'Region']='DH'
            elif mutation=='excluded':d.loc[0,['DateCode','AnimalID']]=['250401','Control_ZT3_250401']
            elif mutation=='duplicate':d=pd.concat([d,d.iloc[[0]]],ignore_index=True)
            else:d.loc[0,'StrictEvokedSelected']=None
            with self.subTest(mutation=mutation),self.assertRaises(ValueError):validate_scope(d)

    def test_metric_eligibility_controls_each_aggregate(self):
        keys=dict(Condition='Control',ZT=3,DateCode='230925',AnimalID='Control_ZT3_230925',
                  Region='DH',ProtocolID='10Hz_30s',Domain='VoltagePXP')
        rows=[]
        for metric, values, eligible in [('EF_AccumulationOverClearance',[2.,8.],[True,True]),
                                        ('TauDecay_s',[10.,999.],[True,False]),
                                        ('UndershootMagnitude',[float('nan'),float('nan')],[False,False])]:
            for repeat,(value,valid) in enumerate(zip(values,eligible),1):
                rows.append(keys|dict(Metric=metric,Value=value,Eligible=valid,Repeat=repeat,
                                     Units='s' if metric=='TauDecay_s' else 'dimensionless',
                                     EligibilityStatus='ELIGIBLE' if valid else 'UNKNOWN',Reason='fixture'))
        out=aggregate_metrics(pd.DataFrame(rows)).set_index('Metric')
        self.assertAlmostEqual(out.loc['EF_AccumulationOverClearance','Value'],4.)
        self.assertEqual(out.loc['TauDecay_s','Value'],10.)
        self.assertEqual(out.loc['TauDecay_s','NEligibleTrials'],1)
        self.assertTrue(pd.isna(out.loc['UndershootMagnitude','Value']))
        self.assertEqual(out.loc['UndershootMagnitude','NEligibleTrials'],0)


if __name__=='__main__':unittest.main(verbosity=2)
