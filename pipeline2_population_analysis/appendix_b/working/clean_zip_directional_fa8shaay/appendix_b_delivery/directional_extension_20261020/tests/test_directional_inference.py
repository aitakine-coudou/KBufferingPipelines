"""Synthetic contracts for the appendix-only directional extension."""
import importlib.util
import csv
import io
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

module_path = Path(__file__).resolve().parents[1]/'scripts/directional_inference.py'
spec = importlib.util.spec_from_file_location('directional_inference', module_path)
d = importlib.util.module_from_spec(spec); spec.loader.exec_module(d)


def authority():
    rows=[]
    for i in range(45):
        condition='Control' if i<21 else 'Epileptic'
        date='250402' if i==44 else f'{230001+i:06d}'
        zt=15 if i==44 else 3
        rows.append(dict(Condition=condition,ZT=zt,DateCode=date,
            AnimalID=f'{condition}_ZT{zt}_{date}',FinalPrimaryInclude=True,ExpectedRegions='DH;VH'))
    rows += [dict(Condition='Control',ZT=3,DateCode='250401',AnimalID='Control_ZT3_250401',FinalPrimaryInclude=False,ExpectedRegions='DH;VH'),
             dict(Condition='Epileptic',ZT=8,DateCode='240515',AnimalID='Epileptic_ZT8_240515',FinalPrimaryInclude=False,ExpectedRegions='DH;VH')]
    return pd.DataFrame(rows)


def metric(animal='Control_ZT3_230001',region='DH',name='PeakAmplitude',value=1.,eligible=True,repeat=None):
    row=dict(Condition='Control',ZT=3,AnimalID=animal,Region=region,ProtocolID=d.PROTOCOL,
             Domain=d.DOMAIN,Metric=name,Units='s',Value=value,Eligible=eligible)
    if repeat is not None:
        row['Repeat']=repeat
    return row


class DirectionalContracts(unittest.TestCase):
    def test_cohort_exclusion_is_identity_exact(self):
        ledger=authority()
        for name in ['Control_ZT3_250401','Epileptic_ZT8_240515','orphan']:
            with self.subTest(name=name),self.assertRaisesRegex(ValueError,'Excluded or orphan'):
                d.validate_cohort(pd.DataFrame([metric(animal=name)]),ledger)
        r=metric(animal='Epileptic_ZT15_250402');r.update(Condition='Epileptic',ZT=15)
        self.assertEqual(len(d.validate_cohort(pd.DataFrame([r]),ledger)),1)

    def test_identity_and_boolean_rejection(self):
        r=metric();r['ZT']=8
        with self.assertRaisesRegex(ValueError,'identity mismatch'):
            d.canonical_metrics(pd.DataFrame([r]),authority())
        for value in [None,'perhaps']:
            with self.subTest(value=value),self.assertRaises(ValueError):
                d.canonical_metrics(pd.DataFrame([metric(eligible=value)]),authority())

    def test_noninteger_or_nonfinite_zt_cannot_be_coerced_into_cohort(self):
        for value in [3.5,'3.5',np.nan,np.inf,-np.inf]:
            r=metric();r['ZT']=value
            with self.subTest(value=value),self.assertRaisesRegex(ValueError,'finite integer'):
                d.canonical_metrics(pd.DataFrame([r]),authority())

    def test_domain_is_required_explicit_and_historical(self):
        r=metric();del r['Domain']
        with self.assertRaisesRegex(ValueError,'Missing metric fields.*Domain'):
            d.canonical_metrics(pd.DataFrame([r]),authority())
        for value in [None,'','VoltagePXP','ExactHistoricalK']:
            r=metric();r['Domain']=value
            with self.subTest(value=value),self.assertRaisesRegex(ValueError,'explicit HistoricalAppliedK'):
                d.canonical_metrics(pd.DataFrame([r]),authority())

    def test_duplicate_animal_metric_is_not_replication(self):
        with self.assertRaisesRegex(ValueError,'duplicate'):
            d.canonical_metrics(pd.DataFrame([metric(),metric()]),authority())

    def test_pairing_uses_identity_and_metric_specific_admission(self):
        rows=[metric(value=2),metric(region='VH',value=4),
              metric(animal='Control_ZT3_230002',region='VH',value=99),
              metric(animal='Control_ZT3_230003',value=3),
              metric(animal='Control_ZT3_230003',region='VH',value=7,eligible=False)]
        a,b,ids=d.paired_values(pd.DataFrame(rows),'PeakAmplitude','Control',3)
        np.testing.assert_array_equal(a,[4]);np.testing.assert_array_equal(b,[2])
        self.assertEqual(ids,['Control_ZT3_230001'])

    def test_common_ef_repeats_and_exact_geometric_identity(self):
        rows=[]
        for repeat,up,down,ef_eligible in [(1,2.,6.,True),(2,8.,4.,True),(3,99.,99.,False)]:
            rows += [metric(name=d.EF,value=down/up,eligible=ef_eligible,repeat=repeat),
                     metric(name='RiseTime_25_75_s',value=up,repeat=repeat),
                     metric(name='DecayTime_75_25_s',value=down,repeat=repeat)]
        animals=pd.DataFrame([metric(name=d.EF,value=np.sqrt(3*.5))])
        out,checks=d.matched_ef_components(pd.DataFrame(rows),animals)
        self.assertEqual(set(out.RepeatIDsUsed),{'1;2'})
        up=out.loc[out.Metric.eq(d.UP),'Value'].iloc[0]
        down=out.loc[out.Metric.eq(d.DOWN),'Value'].iloc[0]
        self.assertAlmostEqual(up,4.)
        self.assertAlmostEqual(down,np.sqrt(24.))
        self.assertAlmostEqual(np.log(animals.Value.iloc[0]),np.log(down)-np.log(up))
        self.assertLess(checks.MaxAbsTrialLogIdentityError.max(),1e-12)

    def test_ef_inconsistent_duration_cannot_be_admitted(self):
        rows=[metric(name=d.EF,value=2,repeat=1),metric(name='RiseTime_25_75_s',value=1,repeat=1),
              metric(name='DecayTime_75_25_s',value=3,repeat=1)]
        with self.assertRaisesRegex(ValueError,'identity failed'):
            d.matched_ef_components(pd.DataFrame(rows),pd.DataFrame([metric(name=d.EF,value=2)]))

    def test_log_scale_never_repairs_zero_or_negative(self):
        for values in [[0,1],[-1,2]]:
            with self.subTest(values=values),self.assertRaisesRegex(ValueError,'strictly positive'):
                d.scale_for('PeakAmplitude',values)

    def test_superiority_is_strict_and_ties_are_separate(self):
        r=d.probability_superiority([1,2],[1,2],draws=1000,seed=1)
        self.assertEqual(r['ProbabilitySuperiority'],.25)
        self.assertEqual(r['ProbabilityTie'],.5)
        self.assertGreaterEqual(r['POS_CI95Low'],0)
        self.assertLessEqual(r['POS_CI95High'],1)

    def test_independent_labels_cannot_pair_same_animal(self):
        rows=[metric(value=1),metric(value=2)]
        rows[1].update(Condition='Epileptic')
        with self.assertRaisesRegex(ValueError,'same animal'):
            d.independent_values(pd.DataFrame(rows),'PeakAmplitude',kind='CONDITION',condition='',region='DH',zt=3)

    def test_declared_family_keeps_unavailable_cells(self):
        rows=[]
        for i in range(2):
            rows += [metric(animal=f'Control_ZT3_23000{i+1}',name='PeakBeforeOffset',value=0),
                     metric(animal=f'Control_ZT3_23000{i+1}',region='VH',name='PeakBeforeOffset',value=1)]
        out=d.new_contrasts(pd.DataFrame(rows),{'PeakBeforeOffset'},draws=100,seed=1)
        self.assertEqual(len(out),20)
        self.assertEqual(set(out.FamilySizeDeclared),{20})
        self.assertEqual(out.PValue.notna().sum(),1)
        self.assertEqual(out.AdjustedP.notna().sum(),1)
        self.assertEqual(out.loc[out.PValue.notna(),'AdjustedP'].iloc[0],1.)

    def test_accepted_selection_copies_values_instead_of_retesting(self):
        table=pd.DataFrame([dict(Domain=d.DOMAIN,ProtocolID=d.PROTOCOL,Metric='T1e_Direct_s',
            ContrastType='PAIRED_REGION',ZT_A=np.nan,ZT_B=np.nan,Estimate=6.4034015214725502,
            CI95Low=2.5465796029297256,CI95High=10.569351744630454,AdjustedP=.33807641633728591)])
        out=d.select_existing_contrasts(table)
        pd.testing.assert_frame_equal(out,table)

    def test_summary_preserves_full_64_bit_seed_with_missing_old_seeds(self):
        value=9149521400376033840
        regional=pd.DataFrame([dict(Condition='Control',ZT=3,Seed=value)])
        existing=pd.DataFrame([dict(Condition='Control',ZT=3)])
        output=io.StringIO();d.control_zt3_summary(regional,existing).to_csv(output,index=False)
        rows=list(csv.DictReader(io.StringIO(output.getvalue())))
        self.assertEqual(rows[0]['Seed'],str(value))
        self.assertEqual(rows[1]['Seed'],'')


if __name__=='__main__':
    unittest.main(verbosity=2)
