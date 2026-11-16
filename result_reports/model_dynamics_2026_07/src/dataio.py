from __future__ import annotations
import os, sys
from pathlib import Path
import pandas as pd

DEFAULT_PACKAGE = Path(os.environ.get("ASTRO_PACKAGE_DIR", "/mnt/data/astro_pkg/astrocyte_dynamical_analysis_package"))
BUNDLED = Path(__file__).resolve().parents[1] / "data" / "selected_representative_parameters.csv"

def load_representatives(package_dir: Path|str=DEFAULT_PACKAGE) -> pd.DataFrame:
    p=Path(package_dir)
    reps_path=p/"outputs/dynamical_atlas/tables/representative_configurations.csv"
    feat_path=p/"outputs/mechanistic_classifier/tables/all_top_trial_features_and_acceptance.csv"
    if reps_path.exists() and feat_path.exists():
        reps=pd.read_csv(reps_path); feat=pd.read_csv(feat_path)
        keys=["db_file","trial_number","experiment","current_na"]
        full=reps[keys+["representative_label"]].merge(feat,on=keys,how="left",suffixes=("","_feature"))
        return full.sort_values(["experiment","current_na","representative_label"]).reset_index(drop=True)
    if not BUNDLED.exists():
        raise FileNotFoundError(f"Neither the full source package nor bundled representative table was found: {BUNDLED}")
    return pd.read_csv(BUNDLED)

def source_module(package_dir: Path|str=DEFAULT_PACKAGE):
    p=Path(package_dir); scripts=p/"scripts"
    if not (scripts/"astro_mechanistic_classifier.py").exists():
        return None
    if str(scripts) not in sys.path: sys.path.insert(0,str(scripts))
    import astro_mechanistic_classifier as amc
    return amc
