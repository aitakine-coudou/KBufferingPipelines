"""Local contracts for the additive Barium analysis; never writes earlier runs."""
from __future__ import annotations
import contextlib
import hashlib
import importlib.metadata as md
import json
import os
import platform
import socket
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
from stage337.common import (CURRENTS, FEATURES, PARAMS, DEFAULTS, ContractError,
                             require, sha, atomic_json, csv, bools, feature)
from . import VERSION

PEAK = "peak_depolarization_mV"
GAMMAS = [0.,1e-6,1e-5,1e-4,3e-4,1e-3,3e-3,1e-2,.03,.1,.3,.6,1.]
LANES = ["strict", "predictive"]
COVERAGES = [6,5,4]

def read(path, **kwargs):
    kwargs.setdefault("float_precision", "round_trip")
    kwargs.setdefault("low_memory", False)
    return pd.read_csv(path, **kwargs)

def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, allow_nan=False,
                                     separators=(",", ":")).encode()).hexdigest()

def readj(path): return json.loads(Path(path).read_text())

def environment():
    names = ["numpy", "pandas", "scipy", "scikit-learn", "statsmodels", "patsy", "matplotlib"]
    return {"python":sys.version,"platform":platform.platform(),
            "executable":str(Path(sys.executable).resolve()),
            "packages":{n:md.version(n) for n in names}}

def normalized_operator(row):
    require(set(PARAMS).issubset(row), "Incomplete numerical MFA operator")
    d={k:float(row[k]) for k in PARAMS}
    require(all(np.isfinite(list(d.values()))), "Nonfinite MFA operator")
    for k,v in d.items():
        if k=="gate_midpoint_shift_mM":
            require(v>=0, "Negative midpoint shift is outside the imported MFA design")
        else: require(v>0, "Frozen MFA factors must be positive before Barium")
    require(d["gki_factor"]==1., "Imported MFA mapping already modifies gKir")
    return {k:(0. if v==0 else v) for k,v in d.items()}

def op_id(op): return "O"+digest(normalized_operator(op))[:24]

def is_identity(op): return all(float(op[k])==float(DEFAULTS[k]) for k in PARAMS)

def pack_scenario(maps, sources):
    # No family label affects numerical transformation. Preserve aliases elsewhere.
    return "S"+digest({"maps":maps,"source_ids":sorted(map(str,sources))})[:24]

def load(config):
    cp=Path(config).expanduser().resolve(strict=True); c=readj(cp)
    require(c.get("version")==VERSION,"Wrong Stage339 config version")
    require(c["lanes"]==LANES and c["coverages"]==COVERAGES,"Do not change frozen acceptance strata")
    require(c["selection_uses_peak_signature"] is False and c["selection_uses_classifier"] is False,
            "This branch selects by endpoint acceptance only")
    gs=c["gamma_values"]
    require(len(gs)==len(set(gs)) and 0 in gs and 1 in gs and all(0<=g<=1 for g in gs),"Invalid gamma grid")
    return c,cp,Path(c["output_dir"])

def configure(hconfig, output_config, run_name="stage339_diagnostic_barium", reachability_only=False):
    from stage338.core import load as oldload
    hc=Path(hconfig).expanduser().resolve(strict=True)
    h,_,ho=oldload(hc)
    require(str(h.get("version","")).startswith("3.3.8.2"),"Use the passed v3382 run, not v338 or v3381")
    out=ho.parent/run_name
    require(out.parent.resolve()==ho.parent.resolve() and out!=ho,"Output must be a NEW sibling")
    cp=Path(output_config).expanduser().resolve()
    require(not cp.exists() and not out.exists(),"Config/output exists; use a new name, never overwrite")
    c={"version":VERSION,"stage338_config":str(hc),"output_dir":str(out),
       "pipeline_root":str(Path(h["pipeline_root"]).resolve()),
       "include_reachability":True,"include_saved_stage337_finalists":not reachability_only,
       "gamma_values":GAMMAS,"lanes":LANES,"coverages":COVERAGES,
       "primary_coverage":6,"simulation_admission_minimum_coverage":4,
       "dt_ms":float(h["dt_ms"]),"timeout_s":120,
       "replay_rtol":1e-5,"replay_atol":1e-6,
       "selection_uses_peak_signature":False,"selection_uses_classifier":False,
       "first_layer_definition":"expected-region acceptance; overlap allowed",
       "second_layer_policy":"peak only, separate descriptor; never gates this branch",
       "sequence_semantics":"cumulative parameter composition, separate condition protocols; not state-continuous drug perfusion",
       "inference":"conditional adaptive model diagnostic, not independent confirmation"}
    atomic_json(c,cp);return c

def seal(out,name,paths):
    record={"outputs":{str(Path(p).resolve()):sha(p) for p in paths}}
    atomic_json(record,Path(out)/"receipts"/(name+".json"))
    return record

def check_seal(out,name):
    p=Path(out)/"receipts"/(name+".json")
    require(p.exists(), f"Run stage {name} first")
    rec=readj(p)
    for f,h in rec["outputs"].items():require(Path(f).is_file() and sha(f)==h,f"Modified frozen {name} product: {f}")
    return rec

@contextlib.contextmanager
def run_lock(out,stage):
    out=Path(out);out.mkdir(parents=True,exist_ok=True); p=out/"RUNNING.lock"
    try:fd=os.open(p,os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600)
    except FileExistsError:raise ContractError(f"Another run or interrupted process owns {p}; check before removing it")
    with os.fdopen(fd,"w") as f:json.dump({"pid":os.getpid(),"host":socket.gethostname(),"stage":stage,"time":time.time()},f)
    try:yield
    finally:p.unlink(missing_ok=True)

def verify(c,cp,out):
    p=out/"contract.json";require(p.exists(),"Run preflight first")
    d=readj(p);require(d["config_sha256"]==sha(cp),"Stage339 config changed")
    require(d["environment"]==environment(),"Environment changed since preflight")
    for path,h in d["files"].items():require(Path(path).is_file() and sha(path)==h,f"Protected input/code changed: {path}")
    return digest(d)
