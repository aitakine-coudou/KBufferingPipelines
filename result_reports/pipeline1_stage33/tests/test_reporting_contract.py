"""Tests of the supplied numerical evidence and the read-only report outputs."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'inputs/stage337'

def read(n):return pd.read_csv(D/n,low_memory=False)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def test_retained_panel_identity_and_six_current_profiles():
    s=read('sources_frozen.csv');b=read('baseline_canonical.csv.gz')
    assert s.r.value_counts().to_dict()=={'DH':12,'VH':8}
    assert s.sid.nunique()==20 and not b.duplicated(['sid','current']).any()
    assert b.groupby('sid').current.nunique().eq(6).all()
    assert s.regularized_path_n_currents_accepted.eq(6).all()
    assert s.profile_structural_pass_count.eq(6).all()

def test_experimental_units_preserved():
    e=read('experimental_cells.csv.gz')
    assert len(e)==222 and e.cluster.nunique()==37
    assert not e.duplicated(['cluster','current']).any()
    assert e.groupby('cluster').current.nunique().eq(6).all()

def test_strict_and_predictive_not_assumed_nested():
    r=read('acceptance_radii.csv')
    assert (r.predictive_radius<r.strict_radius).any()
    assert (r.predictive_radius>r.strict_radius).any()

def test_finalist_denominators_match_saved_source_records():
    f=read('finalist_current_rows.csv.gz');e=read('finalist_source_evidence.csv')
    g=f.groupby(['candidate_id','sid'])[['expected_strict','expected_predictive']].sum().reset_index()
    m=g.merge(e,on=['candidate_id','sid'],validate='one_to_one')
    assert np.array_equal(m.expected_strict,m.strict_n)
    assert np.array_equal(m.expected_predictive,m.predictive_n)
    assert len(f)==6480 and len(e)==1080 and f.candidate_id.nunique()==66

def test_peak_changes_reproduce_saved_candidate_contrasts():
    f=read('finalist_current_rows.csv.gz');b=read('baseline_canonical.csv.gz');reg=read('candidate_registry.csv.gz').set_index('candidate_id')
    g=f.merge(b[['sid','current','peak_depolarization_mV']],on=['sid','current'],suffixes=('','__C'),validate='many_to_one')
    x=np.arange(1.,7.)-3.5
    for cid,rows in g.groupby('candidate_id'):
        vals={}
        for r,z in rows.groupby('r'):
            slopes=[float((h.sort_values('current').peak_depolarization_mV-h.sort_values('current').peak_depolarization_mV__C).to_numpy()@x/17.5) for _,h in z.groupby('sid')]
            vals[r]=np.mean(slopes)
        recorded=reg.loc[cid]
        assert np.isclose(vals['DH'],recorded.peak_delta_DH,rtol=1e-7,atol=1e-9)
        assert np.isclose(vals['VH'],recorded.peak_delta_VH,rtol=1e-7,atol=1e-9)
        assert np.isclose(vals['DH']-vals['VH'],recorded.peak_delta_DH_minus_VH,rtol=1e-7,atol=1e-9)

def test_no_primary_leader_pass_is_rebranded_as_success():
    h=read('hypothesis_summary.csv');a=read('signature_compatible_alternatives.csv')
    assert len(h)==56 and not h.peak_compatible.any()
    assert len(a)==10 and a.peak_compatible.all()
    assert a.DH_q.eq('BARIUM').all() and a.balanced_ge4.eq(0).all()

def test_no_fabricated_completed_sequential_result():
    c=pd.read_csv(ROOT/'analysis_availability.csv')
    g=c[c.stage=='Locked sequential MFA → MFA+Ba calculation']
    assert len(g)==1 and not g.available.iloc[0]
    assert not list((ROOT/'figures').glob('13_sequential/*.png'))

def test_every_plot_has_source_caption_formats_and_hash():
    m=pd.read_csv(ROOT/'figure_manifest.csv')
    assert m.figure_id.is_unique and len(m)>=400
    assert m.source_tables.notna().all() and m.interpretation.notna().all()
    for _,v in m.iterrows():
        for ext in ['png','pdf','svg']:assert (ROOT/v[ext]).is_file()
        assert sha(ROOT/v.png)==v.sha256

def test_derived_metadata_discrepancy_is_exposed():
    a=pd.read_csv(ROOT/'tables/source_derived_metadata_audit.csv')
    assert int((~a.Pkgap_metadata_matches).sum())==18
    assert np.isfinite(a.recomputed_d_times_pk).all()

def test_unnamed_age_inference_is_not_claimed():
    a=json.loads((ROOT/'tables/age_subset_audit.json').read_text())
    assert a['age_ids_laboratory_confirmed'] is False
    assert a['BH_family']==33
    assert a['original_primary_targets_modified'] is False
