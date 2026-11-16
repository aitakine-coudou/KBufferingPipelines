import json
import unittest
import numpy as np
import pandas as pd
from kbuffer_full.protocol_family_r9a import train_extension,mixed_minus_equal,infer_family


def metric_rows(metric='PeakAmplitude',short=2.,long=6.,eligible=True):
    return pd.DataFrame([dict(Domain='VoltagePXP',Condition='Control',ZT=3,DateCode='230925',
        AnimalID='Control_ZT3_230925',Region='DH',ProtocolID=p,Metric=metric,Units='dimensionless' if metric.startswith('Log') or metric=='UndershootPresence' else 'V',
        Value=v,Eligible=eligible,NTrials=n,RepeatIDsUsed=ids,MissingReason='' if eligible else 'SOURCE_REJECTED')
        for p,v,n,ids in [('10Hz_10s',short,1,'1'),('10Hz_30s',long,2,'1;2')]])


class ProtocolFamilyTests(unittest.TestCase):
    def test_positive_uses_logratio_without_dividing_by_three(self):
        q=train_extension(metric_rows()).iloc[0]
        self.assertAlmostEqual(q.Value,np.log(3.));self.assertTrue(q.Eligible)
        self.assertEqual(q.ShortValue,2.);self.assertEqual(q.LongValue,6.)

    def test_logef_and_presence_use_differences(self):
        q=train_extension(metric_rows('LogEF_AccumulationOverClearance',-.3,.2)).iloc[0]
        self.assertAlmostEqual(q.Value,.5);self.assertEqual(q.Transform,'LONG_MINUS_SHORT')
        q=train_extension(metric_rows('UndershootPresence',0.,.5)).iloc[0]
        self.assertEqual(q.Value,.5);self.assertTrue(q.Eligible)

    def test_zero_nonnegative_exposure_is_valid_difference(self):
        q=train_extension(metric_rows('NegativeExposureMagnitude',0.,0.)).iloc[0]
        self.assertEqual(q.Value,0.);self.assertTrue(q.Eligible)

    def test_positive_log_metric_zero_is_explicit_missing(self):
        q=train_extension(metric_rows(short=0.)).iloc[0]
        self.assertFalse(q.Eligible);self.assertTrue(np.isnan(q.Value))
        self.assertIn('NONPOSITIVE',q.MissingReason)

    def test_rejected_component_is_not_rescued_by_finite_value(self):
        d=metric_rows();d.loc[1,'Eligible']=False;d.loc[1,'MissingReason']='SOURCE_REJECTED'
        q=train_extension(d).iloc[0]
        self.assertFalse(q.Eligible);self.assertIn('LONG:SOURCE_REJECTED',q.MissingReason)

    def test_cross_protocol_trials_are_not_paired(self):
        q=train_extension(metric_rows()).iloc[0]
        self.assertEqual(q.ShortNTrials,1);self.assertEqual(q.LongNTrials,2)
        self.assertEqual(q.NTrials,3);self.assertEqual(q.TechnicalPairing,'NOT_ASSUMED_ACROSS_PROTOCOLS')
        self.assertEqual(q.ShortRepeatIDs,'1');self.assertEqual(q.LongRepeatIDs,'1;2')

    def test_required_boolean_remains_strict(self):
        for bad in [None,'perhaps']:
            d=metric_rows();d['Eligible']=d.Eligible.astype(object);d.loc[0,'Eligible']=bad
            with self.assertRaises(ValueError):train_extension(d)

    def test_missing_protocol_cannot_be_replaced_with_equalpulse(self):
        d=metric_rows();d.loc[1,'ProtocolID']='5Hz_20s'
        q=train_extension(d).iloc[0]
        self.assertFalse(q.Eligible);self.assertIn('LONG_PROTOCOL_ABSENT',q.MissingReason)

    def test_scope_difference_is_matched_by_animal_identity(self):
        m=metric_rows().iloc[:1].copy();m['Metric']='Robustness_SignedSlope';m['Value']=.8;m['ProtocolID']='MULTI_PROTOCOL'
        e=m.copy();e['Value']=-.2
        q=mixed_minus_equal(m,e).iloc[0];self.assertAlmostEqual(q.Value,1.)
        m['AnimalID']='OTHER';q=mixed_minus_equal(m,e).iloc[0]
        self.assertFalse(q.Eligible);self.assertTrue(np.isnan(q.Value))

    def test_declared_family_keeps_unavailable_hypotheses(self):
        rows=[]
        for z in [3,8,15]:
            for c in ['Control','Epileptic']:
                for i in [0,1]:
                    for region in ['DH','VH']:
                        rows.append(dict(Domain='VoltagePXP',Condition=c,ZT=z,AnimalID=f'{c}_{z}_{i}',Region=region,
                          ProtocolID='TRAIN_EXTENSION_10HZ',Metric='TrainExtension__PeakAmplitude',Units='dimensionless',
                          Value=.2+i*.1+(c=='Epileptic')*.3+(region=='VH')*.1,Eligible=not(z==15 and c=='Epileptic'),
                          NTrials=3,MissingReason='SOURCE_REJECTED' if z==15 and c=='Epileptic' else ''))
        result=infer_family(pd.DataFrame(rows),'TEST_FAMILY',54,within=True,bootstrap=20)
        contrasts=result['contrasts'];self.assertEqual(len(contrasts),54)
        self.assertTrue(contrasts.FamilySizeDeclared.eq(54).all())
        self.assertTrue(contrasts.loc[contrasts.PValue.isna(),'AdjustedP'].isna().all())
        # Four-cell cross-ZT interactions legitimately use8 unique animals;
        # no contrast multiplies those biological counts by3 technical records.
        limits={'CONDITION':4,'PAIRED_REGION':2,'CONDITION_REGION':4,'ZT':4,
                'REGION_ZT':4,'CONDITION_ZT':8,'CONDITION_REGION_ZT':8,'WITHIN_ANIMAL_PROTOCOL':2}
        for row in contrasts.itertuples():
            self.assertLessEqual(row.NAnimalsContributing,limits[row.ContrastType])
        condition=contrasts[contrasts.ContrastType.eq('CONDITION')&contrasts.ZT.eq(3)]
        self.assertTrue(condition.NAnimalsContributing.eq(4).all())
        cells=contrasts[contrasts.ContrastType.eq('WITHIN_ANIMAL_PROTOCOL')]
        self.assertTrue(cells.N_A.le(2).all())


if __name__=='__main__':unittest.main()
