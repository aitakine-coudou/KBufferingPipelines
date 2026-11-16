"""Deterministic metadata-only protocol-family reference contracts."""
import copy
import json
import unittest
import numpy as np
import pandas as pd
from kbuffer_full.protocol_reference_r9a import (
    PRIMARY, EQUAL100, KEYS, validate_saved_reference, equal100_vulnerability,
    train_extension_residual, mixed_equal_comparison, group_inference,
)


def fixture(B=12):
    rows=[];folds=[]
    control=['c0','c1','c2','c3']
    for cond,ids in [('Control',control),('Epileptic',['e0'])]:
        for a in ids:
            for reg in ['DH','VH']:
                for p,x,y in zip(PRIMARY,[0.,1.,2.,3.],[-.5,0.,1.,2.]):
                    rid=len(rows)
                    rows.append(dict(Domain='VoltagePXP',Condition=cond,ZT=3,AnimalID=a,Region=reg,
                        ProtocolID=p,ReferenceRowID=rid,PrimaryEligible=True,LogLoad=x,
                        ResilienceResidual=y+(0.2 if reg=='VH' else 0.),ReferenceStatus='SUPPORTED',
                        ReferenceControlN=4,ReferenceTrainNMin=3,ReferenceTrainNMax=3,
                        ReferenceFoldN=1 if cond=='Control' else 4,NTrials=1,RepeatIDsUsed='1',
                        DomainInterpretation='voltage diagnostic'))
                    for omit in ([a] if cond=='Control' else control):
                        ids2=[c for c in control if c!=omit]
                        folds.append(dict(ReferenceRowID=rid,Domain='VoltagePXP',ZT=3,Region=reg,
                            ProtocolID=p,TargetAnimalID=a,TargetCondition=cond,OmittedAnimalID=omit,
                            TrainingAnimalIDsJSON=json.dumps(ids2),NTraining=3,InTrainingLoadSupport=True))
    d=pd.DataFrame(rows)
    # A perfectly shared reference shock must cancel in paired protocol contrasts.
    draws=d.ResilienceResidual.to_numpy()[None,:]+np.arange(B)[:,None]/10
    f=pd.DataFrame(folds)
    counts=np.tile([1,1,1,1],(B,1))
    return d,draws,f,{('VoltagePXP',3):(control,counts)}


class ProtocolReferenceTests(unittest.TestCase):
    def setUp(self):
        self.d,self.draws,self.f,self.counts=fixture()

    def test_equal_requires_exact_three_not_three_any(self):
        d=self.d.copy()
        # 3 eligible primary protocols remain, but a missing equal-pulse point cannot use30s.
        d.loc[(d.AnimalID=='c0')&(d.Region=='DH')&(d.ProtocolID==EQUAL100[0]),'PrimaryEligible']=False
        r=equal100_vulnerability(d,self.draws)
        a=r.animals[(r.animals.AnimalID=='c0')&(r.animals.Region=='DH')].iloc[0]
        self.assertFalse(a.Eligible);self.assertTrue(np.isnan(a.Value))
        self.assertIn('ALL_THREE_EQUAL100',a.MissingReason)
        self.assertEqual(len(r.animals),10)

    def test_equal_ignores_long_train(self):
        a=equal100_vulnerability(self.d,self.draws)
        d=self.d.copy();b=self.draws.copy()
        mask=d.ProtocolID.eq('10Hz_30s')
        d.loc[mask,'ResilienceResidual']=5000
        b[:,mask]=5000
        other=equal100_vulnerability(d,b)
        np.testing.assert_allclose(a.animals.Value,other.animals.Value)
        np.testing.assert_allclose(a.draws,other.draws)
        self.assertAlmostEqual(a.animals.Value.iloc[0],-.75)

    def test_joint_draw_cancellation_and_missing_draw_is_not_refit(self):
        r=train_extension_residual(self.d,self.draws)
        np.testing.assert_allclose(r.draws,1.)
        a=equal100_vulnerability(self.d,self.draws)
        np.testing.assert_allclose(a.draws,-.75)
        b=self.draws.copy();idx=self.d.query("AnimalID=='c0' and Region=='DH' and ProtocolID=='5Hz_20s'").index[0]
        b[0,idx]=np.nan
        q=equal100_vulnerability(self.d,b)
        self.assertTrue(np.isnan(q.draws[0,0]));self.assertEqual(q.animals.BootstrapValidDraws.iloc[0],11)

    def test_extension_needs_both_supported_and_preserves_components(self):
        d=self.d.copy();d.loc[d.ProtocolID.eq('10Hz_30s'),'PrimaryEligible']=False
        q=train_extension_residual(d,self.draws)
        self.assertFalse(q.animals.Eligible.any());self.assertTrue(q.animals.Value.isna().all())
        r=train_extension_residual(self.d,self.draws)
        self.assertAlmostEqual(r.animals.Long30sResidual.iloc[0]-r.animals.Short10sResidual.iloc[0],r.animals.Value.iloc[0])

    def test_self_exclusion_and_exact_matching_are_checked(self):
        validate_saved_reference(self.d,self.draws,self.f)
        f=self.f.copy();f.loc[0,'TrainingAnimalIDsJSON']=json.dumps(['c0','c1','c2'])
        with self.assertRaisesRegex(ValueError,'Self-inclusion'):
            validate_saved_reference(self.d,self.draws,f)
        f=self.f.copy();f.loc[0,'ProtocolID']='5Hz_20s'
        with self.assertRaisesRegex(ValueError,'stratum mismatch'):
            validate_saved_reference(self.d,self.draws,f)
        f=self.f.copy();f.loc[0,'InTrainingLoadSupport']=False
        with self.assertRaisesRegex(ValueError,'lacks supported'):
            validate_saved_reference(self.d,self.draws,f)

    def test_n1_has_no_population_interval_or_pvalue(self):
        e=equal100_vulnerability(self.d,self.draws);t=train_extension_residual(self.d,self.draws)
        g,gd,s=group_inference([e,t],self.d,self.counts)
        self.assertTrue(g.PValue.isna().all())
        epi=g[g.Contrast.str.startswith('Epileptic-Control')]
        self.assertTrue(epi.InferenceStatus.str.startswith('POINT_ESTIMATE_ONLY_N_LT_2').all())
        self.assertTrue(epi.CI95Low.isna().all());self.assertTrue(epi.CI95High.isna().all())
        np.testing.assert_array_equal(s[('VoltagePXP',3,'Control')][1],self.counts[('VoltagePXP',3)][1])
        self.assertEqual(gd.shape,(12,len(g)))

    def test_mixed_comparison_same_animal_and_same_draw(self):
        e=equal100_vulnerability(self.d,self.draws)
        m=e.animals[KEYS].copy()
        m['VulnerabilitySlope']=e.animals.Value-.2
        m['VulnerabilityStatus']='ESTIMATED';m['NProtocolPoints']=4;m['ProtocolsUsed']=';'.join(PRIMARY)
        r=mixed_equal_comparison(e,m,e.draws-.2)
        np.testing.assert_allclose(r.animals.Value,-.2)
        np.testing.assert_allclose(r.draws,-.2)
        self.assertTrue(r.animals.MixedIncludes30s.all())
        # One missing mixed draw must stay missing in the difference.
        md=e.draws.copy();md[1,0]=np.nan
        r=mixed_equal_comparison(e,m,md)
        self.assertTrue(np.isnan(r.draws[1,0]))

    def test_duplicate_protocol_row_and_draw_misalignment_rejected(self):
        with self.assertRaisesRegex(ValueError,'Duplicate'):
            validate_saved_reference(pd.concat([self.d,self.d.iloc[[0]]]),self.draws,self.f)
        with self.assertRaisesRegex(ValueError,'align'):
            validate_saved_reference(self.d,self.draws[:,:-1],self.f)

    def test_healthy_weights_are_shared_not_independently_resampled(self):
        r=train_extension_residual(self.d,self.draws)
        # Give each Control its own extension phenotype and make every saved
        # healthy draw select only c0. Group target mean must then equal c0,
        # rather than a fresh random healthy-target draw.
        for i,row in r.animals.iterrows():
            if row.Condition=='Control':
                r.animals.loc[i,'Value']=float(row.AnimalID[1:])
                r.draws[:,i]=float(row.AnimalID[1:])
        ids,c=self.counts[('VoltagePXP',3)]
        c=np.zeros_like(c);c[:,0]=4
        g,gd,s=group_inference([r],self.d,{('VoltagePXP',3):(ids,c)})
        ix=g[g.Contrast.eq('Epileptic-Control_DH')].index[0]
        # Epi synthetic extension is1, and all target healthy weight is c0=0.
        np.testing.assert_allclose(gd[:,ix],1.)
        np.testing.assert_array_equal(s[('VoltagePXP',3,'Control')][1],c)

    def test_fractional_or_negative_healthy_counts_rejected(self):
        r=train_extension_residual(self.d,self.draws)
        ids,c=self.counts[('VoltagePXP',3)]
        for bad in ([1.5,.5,1,1],[-1,3,1,1]):
            c2=np.tile(bad,(len(c),1))
            with self.assertRaisesRegex(ValueError,'schedule mismatch'):
                group_inference([r],self.d,{('VoltagePXP',3):(ids,c2)})

    def test_protocol_unknown_does_not_become_supported(self):
        d=self.d.copy();d['PrimaryEligible']=d.PrimaryEligible.astype(object);d.loc[0,'PrimaryEligible']=np.nan
        with self.assertRaises(ValueError):
            validate_saved_reference(d,self.draws,self.f)

    def test_zero_load_range_is_not_a_slope(self):
        d=self.d.copy();d['LogLoad']=0.
        r=equal100_vulnerability(d,self.draws)
        self.assertFalse(r.animals.Eligible.any())
        self.assertTrue(r.animals.MissingReason.eq('NOT_ESTIMABLE_LOAD_NO_VARIATION').all())


if __name__=='__main__':unittest.main()
