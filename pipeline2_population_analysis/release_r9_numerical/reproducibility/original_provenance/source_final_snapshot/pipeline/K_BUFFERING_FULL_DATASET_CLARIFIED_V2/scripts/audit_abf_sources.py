#!/usr/bin/env python3
"""Inventory ABF files as calibration or continuous experimental fallback.

ABF is not silently substituted for DAT because continuous event alignment must
be verified from tags/LFP. This audit proves whether an ABF fallback exists and
records the tags/channels needed for a controlled fallback.
"""
from __future__ import annotations
import argparse,json,re
from pathlib import Path
import sys

# Shared admission contract in the complementary base engine.
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.ingress import validate_manifest
import pandas as pd


def read_meta(path:Path):
    # pyABF resolves ABF1/2 string indices, native units and tag time bases.
    # Metadata-only loading must not allocate/read the recorded waveform array.
    import pyabf
    abf=pyabf.ABF(path,loadData=False,cacheStimulusFiles=False)
    tags=list(zip(abf.tagTimesSec,abf.tagComments))
    return {'ABFVersion':abf.abfVersionString,'SamplingPerChannel_Hz':abf.dataRate,
            'ChannelCount':abf.channelCount,'Channels':';'.join(abf.adcNames),
            'ChannelUnits':';'.join(abf.adcUnits),
            'Tags':'; '.join(f'{float(t):.3f}:{str(c).strip()}' for t,c in tags),
            'TagCount':len(tags),'Duration_s':abf.dataLengthSec,
            'MetadataReader':'pyabf','MetadataReaderVersion':pyabf.__version__,
            'RoleEvidence':'TAG_KEYWORD_CLASSIFICATION_NOT_CALIBRATION_VALIDATION'}

def classify(meta):
    t=str(meta.get('Tags','')).lower();
    if re.search(r'\b(?:0|0\.3|0\.6|1\.25|2\.5|5|10)\s*mm\b|regular acsf|calib',t):return 'CALIBRATION'
    if re.search(r'\b(?:2\.5|5|10|100)\s*hz|train|slice\s*[12]|dhpc|vhpc|\b(?:dh|vh|cond|conditioning)\b|barium',t):return 'CONTINUOUS_EXPERIMENT'
    return 'UNCLASSIFIED'

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--data-root',type=Path,required=True);ap.add_argument('--manifest',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    m=validate_manifest(pd.read_csv(args.manifest,dtype={'DateCode':str}));m=m[m.Include];rows=[]
    for _,r in m.iterrows():
        folder=args.data_root/str(r.RelativeFolder)
        for p in sorted({*folder.rglob('*.abf'),*folder.rglob('*.ABF')}):
            try:meta=read_meta(p);status='SUCCESS';err=''
            except Exception as exc:meta={};status='FAILED';err=repr(exc)
            rows.append({'Condition':r.Condition,'ZT':int(r.ZT),'DateCode':str(r.DateCode),'AnimalID':r.AnimalID,'ABFFile':str(p),'RelativeABF':str(p.relative_to(folder)),'Status':status,'Error':err,**meta,'ABFRole':classify(meta)})
    d=pd.DataFrame(rows);d.to_csv(args.output/'abf_source_inventory.csv',index=False)
    summary={'Files':len(d),'CalibrationABF':int((d.ABFRole=='CALIBRATION').sum()) if len(d) else 0,'ContinuousExperimentABF':int((d.ABFRole=='CONTINUOUS_EXPERIMENT').sum()) if len(d) else 0,'Failed':int((d.Status=='FAILED').sum()) if len(d) else 0,'Policy':'ABF continuous traces are audited; DAT remains automatic primary because ABF event alignment requires tags/LFP validation'}
    (args.output/'ABF_AUDIT_SUMMARY.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
