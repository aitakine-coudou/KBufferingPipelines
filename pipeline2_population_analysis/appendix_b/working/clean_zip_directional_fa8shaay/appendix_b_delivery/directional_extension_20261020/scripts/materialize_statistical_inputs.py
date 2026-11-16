"""Copy small accepted statistical inputs verbatim; no numerical calculation.

This workspace-only preparation is unnecessary for re-executing inference from
the delivered small CSVs. CSV lexical values and accepted comparison fields are
preserved exactly, including existing tests and adjusted P values.
"""
import csv
import hashlib
import json
from pathlib import Path
import shutil

HERE=Path(__file__).resolve().parents[1]
ROOT=HERE.parents[1]
R9=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_full_advanced_r9_20261017T183242Z'
SNAPSHOT=R9/'provenance/source_final_snapshot/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full'
data=HERE/'data';data.mkdir(exist_ok=True)
module=HERE/'accepted_methods/kbuffer_full';module.mkdir(parents=True,exist_ok=True)
hashes=[]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def copy_csv(original,target,predicate,columns=None):
    with original.open(newline='') as handle:
        reader=csv.DictReader(handle); columns=columns or reader.fieldnames
        rows=[{k:r[k] for k in columns} for r in reader if predicate(r)]
    with target.open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=columns);writer.writeheader();writer.writerows(rows)
    hashes.append(dict(Original=str(original.relative_to(ROOT)),OriginalSHA256=digest(original),
                       Copy=str(target.relative_to(HERE)),CopySHA256=digest(target),Rows=len(rows),
                       Transformation='LEXICAL_CSV_ROW_AND_COLUMN_SUBSET_ONLY'))


def primary(row):
    return row['Domain']=='HistoricalAppliedK' and row['ProtocolID']=='10Hz_30s'


copy_csv(R9/'05_corrected_database/animal_protocol_metrics.csv',data/'accepted_animal_metrics.csv',primary,
    ['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Domain','Metric','Units','Value',
     'Eligible','NTrials','NEligibleTrials','RepeatIDsUsed','Aggregation','MissingReason'])
copy_csv(R9/'05_corrected_database/per_trial_metric_eligibility.csv',data/'accepted_trial_metrics.csv',
    lambda r:primary(r) and r['Metric'] in {'EF_AccumulationOverClearance','RiseTime_25_75_s','DecayTime_75_25_s','TimeToPeakFromStim_s'},
    ['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat','Domain','Metric','Units','Value','Eligible','Reason'])
copy_csv(R9/'05_corrected_database/protocol_inference/contrasts.csv',data/'accepted_contrasts.csv',
    lambda r:primary(r) and (r['ContrastType'] in {'PAIRED_REGION','CONDITION'} or
               (r['ContrastType']=='ZT' and float(r['ZT_A'])==3 and float(r['ZT_B']) in {8,15})))
copy_csv(ROOT/'updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv',data/'authoritative_cohort_metadata.csv',lambda r:True,
    ['Condition','ZT','DateCode','AnimalID','FinalPrimaryInclude','ExpectedRegions'])
for name in ['__init__.py','ingress.py','population_inference_r9.py']:
    original=SNAPSHOT/name;target=module/name;shutil.copyfile(original,target)
    hashes.append(dict(Original=str(original.relative_to(ROOT)),OriginalSHA256=digest(original),
                       Copy=str(target.relative_to(HERE)),CopySHA256=digest(target),Transformation='BYTE_IDENTICAL_COPY'))
(data/'statistical_input_manifest.json').write_text(json.dumps(hashes,indent=2)+'\n')
print(json.dumps(hashes,indent=2))
