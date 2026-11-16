"""Parameter, evidence, numerical-table and report checks; no ODE integration."""
from pathlib import Path
import hashlib,json,sys
import numpy as np,pandas as pd,pytest
R=Path(__file__).resolve().parents[1];O=R/'outputs'
sys.path.insert(0,str(R/'gK5/analysis'));import simulation as sim
sys.path.insert(0,str(R/'analysis'));import zt_experiment as zt

def tab(name,k=None):return pd.read_csv((O if k is None else R/f'gK{k}'/'outputs')/name)
def data(k):return tab('analysis_features.csv',k)
def main(k):
 d=data(k);return d[(d.arm=='common')&(d.formulation=='cumulative')&(d.series=='main')]

def test_author_coupling_bytes():
 b=(R/'evidence/Coupling.csv').read_bytes()
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()=='0ef7f3bfe8f96d344ee103b59d014e3a939c6386'
 assert len(b)==1687

def test_coupling_groups():
 c=pd.read_csv(R/'evidence/Coupling.csv');assert len(c)==69
 assert c.groupby(['Region','Time']).size().to_dict()=={('DH',3):11,('DH',8):15,('DH',15):11,('VH',3):12,('VH',8):11,('VH',15):9}

def test_raw_ratios_reproduce_source():
 c=pd.read_csv(R/'evidence/Coupling.csv');a=pd.read_csv(R/'evidence/coupling_group_centers.csv')
 m=c.groupby(['Region','Time']).Count.apply(lambda v:np.exp(np.log(v).mean()))
 for _,r in a.iterrows():assert np.isclose(r.ratio_to_ZT3,m[r.Region,r.Time]/m[r.Region,3],rtol=1e-12)
 assert np.allclose(a[a.Time.eq(3)].ratio_to_ZT3,1)

def test_original_inputs_unchanged():
 for _,r in pd.read_csv(R/'evidence/unchanged_source_files.csv').iterrows():
  assert hashlib.sha256((R/r.file).read_bytes()).hexdigest()==r.sha256

def test_twenty_fixed_model_identities():
 a=pd.read_csv(R/'gK5/inputs/model_coordinates.csv');b=pd.read_csv(R/'gK0/inputs/model_coordinates.csv')
 assert a.equals(b) and len(a)==20 and a.sid.nunique()==20
 assert a.phenotype.value_counts().to_dict()=={'DH':12,'VH':8}

def test_actual_half_gap_and_spatial_intervention():
 for mid in sim.COORD.display_id:
  p=sim.params(mid,'cumulative',0,1);q=sim.params(mid,'cumulative',1,1)
  assert np.isclose(q['Pkgap']/p['Pkgap'],.5)
  assert np.isclose(q['Pkgap'],q['Pk']*q['d'])
  assert np.isclose(q['gs']/p['gs'],.8669547693399716)
  assert np.isclose(q['zth']-p['zth'],8.88818612211339)
  assert q['gkir']==p['gkir'] and q['gt']==p['gt']

def test_zero_Kir_rejected():
 with pytest.raises(ValueError):sim.params('D1','cumulative',1,0)

def test_Kir_and_passive_are_independent():
 p=sim.params('V1','cumulative',1,.1);c=sim.components([-70,1,0,1],0,p)
 assert p['gkir']>0 and p['gk']==5
 assert np.isclose(c['IK'],5*(c['V']-c['EK']))
 p2=dict(p,gk=0);c2=sim.components([-70,1,0,1],0,p2)
 assert c2['IK']==0 and c2['IKir']==c['IKir']

@pytest.mark.parametrize('k',[0,5])
def test_production_complete(k):
 d=data(k);j=tab('job_manifest.csv',k)
 assert len(d)==2560==len(j) and d.record_id.nunique()==2560
 assert set(d.record_id)==set(j.record_id)
 assert d.event.eq('none').all() and np.allclose(d.actual_end_s,d.horizon_s)
 assert d.gamma.min()>0 and sorted(d.gamma.unique())==[.01,.03,.1,.3,.6,1.]

@pytest.mark.parametrize('k',[0,5])
def test_main_coverage_and_gamma(k):
 d=main(k);assert len(d)==360
 assert d.groupby(['mid','condition']).load.apply(lambda x:sorted(x)==[5,10,12.5,15,20,25]).all()
 assert d[d.condition.eq('MFA_BA')].gamma.eq(.1).all()
 assert d.duration_s.eq(30).all() and d.horizon_s.eq(180).all() and d.eps_on_per_s.eq(.1).all()

@pytest.mark.parametrize('k',[0,5])
def test_EF_and_recovery_missingness(k):
 d=main(k);g=d[d.EF.notna()]
 assert np.allclose(g.EF,g.decay/g.rise) and np.allclose(g.phi,np.log(g.EF))
 assert (g.EF>0).all() and (d.loc[d.EF_status!='AVAILABLE','EF'].isna()).all()
 assert d[d.condition.eq('CONTROL')&d.region.eq('DH')&d.load.eq(5)].t1e.isna().all()

def test_unchanged_gK0_CONTROL():
 e=tab('prior_CONTROL_equivalence.csv');assert e.n_matched.eq(520).all()
 assert e.max_abs_difference.eq(0).all() and e.missing_pattern_identical.all()

def test_frozen_rulers_valid():
 for k in [0,5]:
  d=json.loads((R/f'gK{k}/outputs/frozen_distance_rulers.json').read_text())
  for r in d.values():
   a=np.array(r['regularized_cov_scaled']);assert np.linalg.eigvalsh(a).min()>0
   assert r['shrinkage']==.2

def test_complete_burden_and_highfive():
 for k in [0,5]:
  d=tab('paired_profile_displacement.csv',k);a=d[(d.arm=='common')&(d.formulation=='cumulative')]
  assert a[(a.block=='burden')&(a.domain=='six')].complete_profile.all()
  assert a[(a.block=='recovery')&(a.domain=='high5')].complete_profile.all()

def test_pair_denominators():
 d=tab('pairwise_profile_distances.csv',5);d=d[(d.arm=='common')&(d.formulation=='cumulative')&(d.condition=='CONTROL')&(d.block=='burden')&(d.domain=='six')]
 assert d.pair_type.value_counts().to_dict()=={'DH_VH':96,'DH':66,'VH':28}

def test_energy_distances_nonnegative():
 for k in [0,5]:assert (tab('distribution_distances.csv',k).energy.dropna()>=-1e-10).all()
 assert (tab('ZT_distribution_changes.csv').energy_from_ZT3.dropna()>=-1e-10).all()

def test_ZT_records_complete():
 d=tab('ZT_features.csv');j=tab('ZT_job_manifest.csv')
 assert len(d)==4160==len(j) and d.record_id.nunique()==4160
 assert set(d.record_id)==set(j.record_id) and d.event.eq('none').all()
 assert set(d.ZT)=={3,8,15} and d.gkir.gt(0).all()

def test_ZT_primary_keeps_functional_Kir_and_gate():
 d=tab('ZT_parameter_mapping.csv');g=d[d.mapping.eq('dye_to_Pgap')]
 assert g.groupby(['mid','gk']).gkir.nunique().eq(1).all()
 assert g.groupby(['mid','gk']).T50.nunique().eq(1).all()
 assert g.groupby(['mid','gk']).alpha1_over_alpha2.nunique().eq(1).all()
 assert g.Kir_factor.eq(1).all() and g.alpha_s_factor.eq(1).all()

def test_ZT_primary_ratios_applied_once():
 d=tab('ZT_parameter_mapping.csv');d=d[d.mapping.eq('dye_to_Pgap')]
 c=pd.read_csv(R/'evidence/coupling_group_centers.csv').set_index(['Region','Time'])
 for _,row in d.iterrows():assert np.isclose(row.Pgap_factor,c.loc[(row.region,row.ZT),'ratio_to_ZT3'])

def test_alternative_mapping_does_not_doublecount():
 d=tab('ZT_parameter_mapping.csv');g=d[d.mapping.eq('dye_to_alphaS')]
 assert g.Pgap_factor.eq(1).all() and g.Kir_factor.eq(1).all()
 c=pd.read_csv(R/'evidence/coupling_group_centers.csv').set_index(['Region','Time'])
 for _,row in g.iterrows():assert np.isclose(row.alpha_s_factor,c.loc[(row.region,row.ZT),'ratio_to_ZT3'])

def test_protein_proxy_only_supplied_endpoint():
 d=tab('ZT_features.csv');p=d[d.mapping.eq('protein_proxy_ZT15')]
 assert p.ZT.eq(15).all() and p[p.region.eq('VH')].Kir_factor.eq(1.274).all()
 assert p[p.region.eq('DH')].Kir_factor.eq(1).all()
 assert not len(p[p.ZT.eq(8)])

def test_ZT3_reproduces_baseline():
 d=tab('ZT_features.csv');d=d[d.mapping.eq('dye_to_Pgap')&d.series.eq('ZT')&d.formulation.eq('cumulative')&d.load.gt(0)]
 for k in [0,5]:
  a=d[d.gk.eq(k)&d.ZT.eq(3)];b=main(k);b=b[b.condition.eq('CONTROL')]
  m=a.merge(b,on=['mid','load'],suffixes=('_a','_b'),validate='one_to_one')
  assert len(m)==120 and np.allclose(m.absolute_peak_a,m.absolute_peak_b,atol=1e-9)
  assert np.allclose(m.baseline_a,m.baseline_b,atol=1e-9)

def test_finite_window_not_equilibrium():
 d=tab('ZT_features.csv');assert set(d.prep_s)=={20.,300.} and d.horizon_s.eq(180).all()
 a=d[(d.mapping=='dye_to_Pgap')&(d.gk==5)&(d.formulation=='cumulative')&(d.load==25)&(d.ZT==3)]
 p=a.pivot(index='mid',columns='prep_s',values='baseline');assert (p[300]-p[20]).abs().max()>.01

def test_restoration_preserves_population_and_tolerance():
 d=tab('state_preserving_restoration.csv',5);a=d[(d.series=='restore')&(d.load==25)]
 assert len(a)==40 and a.return_stays_5pct_s.notna().all() and a.return_stays_5pct_s.le(150).all()

def test_reference_not_treated_as_experimental():
 d=tab('model_reference_recovery.csv',5)
 assert d.scope.str.contains('not experimental').all()
 a=d[(d.arm=='common')&(d.formulation=='cumulative')&(d.reference=='absolute_amplitude')&(d.condition=='MFA_BA')&(d.region=='VH')]
 assert int(a.within_training_same_region_load_amplitude.sum())==3

def test_baseline_pair_null_preserved():
 for k in [0,5]:assert json.loads((R/f'gK{k}/outputs/baseline_pair_selection.json').read_text())['n_selected']==0

def test_independent_checks_and_retry_recorded():
 d=tab('independent_numerical_checks.csv');assert len(d)==14
 assert d.max_Ko_error_mM.max()<2e-6 and d.event.eq('none').all()
 e=json.loads((O/'numerical_check_attempts.json').read_text());assert len(e)==1 and e[0]['check_id']=='ZT15:V8'
 assert 'after_retry' in d.loc[d.check_id.eq('ZT15:V8'),'kind'].iloc[0]

def test_exact_figure_records():
 m=json.loads((R/'figures/figure_manifest.json').read_text());assert len(m)==39
 for row in m:
  assert hashlib.sha256((R/row['pdf']).read_bytes()).hexdigest()==row['sha256']
  assert (R/row['pdf']).with_suffix('.png').exists()

def test_offline_viewer_has_scope_and_no_external_script():
 s=(R/'ZT_Constellation_Explorer.html').read_text()
 assert '<script src=' not in s and 'static model states' in s and 'gK=5 variant' in s
 assert 'healthy' not in s.lower() or 'healthy-animal' in s.lower()

def test_total_scope():
 d=json.loads((R/'DESIGN_AND_SCOPE.json').read_text())
 assert d['production_counts']['total']==9280 and d['Pkgap_fraction']==.5 and d['primary_remaining_Kir_fraction']==.1
 assert d['manuscript_untouched'] and d['dye_to_parameter_mapping_is_assumption']

def test_final_pdfs_readable_and_counts():
 import fitz
 expected={'K50_NonzeroKir_ZT_Report.pdf':21,'Strong_Coupling_Figures.pdf':7,'ZT_Model_Figures.pdf':6,'Supplementary_Figures.pdf':10}
 for filename,npages in expected.items():
  d=fitz.open(R/filename);assert len(d)==npages
  text='\n'.join(p.get_text() for p in d)
  assert '\ufffd' not in text and len(text)>1000

def test_three_dimensional_vertical_axis_labels():
 import fitz
 for name,label in [('Z02_3D_kinetics','log(EF)'),('Z04_DH_time_ZT','Median K'),('Z05_VH_time_ZT','Median K'),('Z15_DH_EF_surface','Median log(EF)')]:
  d=fitz.open(R/'figures'/(name+'.pdf'));assert label in d[0].get_text()
