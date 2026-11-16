from pathlib import Path
import pandas as pd
import numpy as np
from stage338 import engine
from stage338.core import *


def _sources():
    return pd.DataFrame([{"sid":f"{r}{i}","r":r,"source_configuration_id":f"{r}{i}","expected_phenotype":r}
                         for r,n in [("DH",12),("VH",8)] for i in range(n)])


def _conf():
    return dict(version=VERSION,bounds=BOUNDS,lanes=["strict","predictive"],seed=338,scrambles=4,
                points_per_dimension={"2":256,"3":512},ray_directions_per_family=2,ray_steps=21,
                local_points_per_direction=64,basin_points=64,basin_radius=.04,
                basin_max_coverage_loss=.1,pair_pool_size=8,shortlist_per_hypothesis=3)


def test_smoke_forces_CONTROL_protocol(tmp_path, monkeypatch):
    sources=_sources();csv(sources,tmp_path/"sources.csv")
    canon=[]
    for s in sources.itertuples():
        for cur in CURRENTS:
            canon.append({"sid":s.sid,"r":s.r,"current":cur,**{f:1. for f in FEATURES}})
    csv(pd.DataFrame(canon),tmp_path/"operator_resolution_CONTROL_baseline.csv.gz")
    monkeypatch.setattr(engine,"require_probe",lambda out:None)
    pts=pd.DataFrame([point("alphaS_x_Pkgap",DEFAULTS,"reference",reference="identity"),
                      point("rhoAlpha_x_Pkgap",DEFAULTS,"reference",reference="identity")])
    monkeypatch.setattr(engine,"design",lambda c:pts.copy())
    def fake_run(c,cp,out,jobs,workers=1,scope=None):
        assert jobs.condition.eq("CONTROL").all()
        recs=[]
        for i,row in jobs.reset_index(drop=True).iterrows():
            raw=[]
            for sid in scope:
                r=sources.loc[sources.sid.eq(sid),"r"].iloc[0]
                for cur in CURRENTS:
                    raw.append({"source_configuration_id":sid,"expected_phenotype":r,
                                "target_current_na":cur,"target_condition":"CONTROL",
                                "operator_family":row.family,"operator_point_id":row.point_id,
                                **DEFAULTS,**{f:1. for f in FEATURES},
                                "physical_sanity_pass":True,"simulation_ok":True,"error":"","seconds":.01})
            p=tmp_path/f"r{i}.csv.gz";csv(pd.DataFrame(raw),p)
            recs.append({"path":str(p),"rows":len(raw),"seconds":.01*len(raw),"n_errors":0,"point_id":row.point_id})
        return recs
    monkeypatch.setattr(engine,"run_points",fake_run)
    out=engine.smoke(_conf(),Path("unused"),tmp_path)
    assert out["status"]=="PASS"
    assert out["condition_checked"]=="CONTROL"


def test_operator_control_baseline_is_separate_from_qualification_table(tmp_path):
    sources=_sources()
    rows=[]
    for s in sources.itertuples():
        for cur in CURRENTS:
            rows.append({"sid":s.sid,"r":s.r,"current":cur,**{f:float(cur) for f in FEATURES}})
    csv(pd.DataFrame(rows),tmp_path/"operator_resolution_CONTROL_baseline.csv.gz")
    # A conflicting qualification table must not be consulted by this helper.
    pd.DataFrame([{"sid":"garbage","current":50,PEAK:-999.}]).to_csv(tmp_path/"baseline.csv.gz",index=False,compression="gzip")
    d=operator_control_baseline(tmp_path,sources)
    assert len(d)==20*6 and d[PEAK].min()==50.


def test_peak_slope_uses_passed_operator_resolution_control():
    sources=_sources()
    b=[];raw=[]
    for s in sources.itertuples():
        for j,cur in enumerate(CURRENTS):
            control=float(j+1)
            b.append({"sid":s.sid,"r":s.r,"current":cur,PEAK:control})
            r={"source_configuration_id":s.sid,"expected_phenotype":s.r,"target_current_na":cur,
               "target_condition":"MFA","operator_family":"alphaS_x_Pkgap","operator_point_id":"p",
               **DEFAULTS,"simulation_ok":True,"physical_sanity_pass":True}
            r.update({f:(control+float(j+1) if f==PEAK and s.r=="DH" else control if f==PEAK else 0.) for f in FEATURES})
            raw.append(r)
    reg={("MFA",cur,r):{"center":np.zeros(7),"cov":np.eye(7)*1e9,"feature_names":list(FEATURES),
                         "acceptance_threshold_primary":3.75,"acceptance_threshold_cv":5.}
         for cur in CURRENTS for r in ["DH","VH"]}
    p,_=score_raw(pd.DataFrame(raw),sources,pd.DataFrame(b),reg)
    assert np.isclose(p.loc[p.r.eq("DH"),"delta_peak"].mean(),1.0)
    assert np.isclose(p.loc[p.r.eq("VH"),"delta_peak"].mean(),0.0)
