"""Verify final figure artifacts and package their existing manifests."""
from pathlib import Path
import hashlib,json,re,subprocess
import pandas as pd
from PIL import Image
r=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());f=r/'09_figures'
folders=['main','reference_v2','sensitivity_v2'];manifests=[];input_checks=[];pdf_checks=[]
for folder in folders:
 q=pd.read_csv(f/folder/'figure_manifest.csv');q['Component']=folder;manifests.append(q)
 inputs=pd.read_csv(f/folder/'input_sha256.csv')
 for row in inputs.itertuples():
  p=Path(row.Path);actual=hashlib.sha256(p.read_bytes()).hexdigest()
  assert actual==row.SHA256
  input_checks.append(dict(Path=str(p),SHA256=actual,Unchanged=True))
index=pd.concat(manifests,ignore_index=True)
assert len(index)==40 and index.Path.nunique()==40
for row in index.itertuples():
 p=Path(row.Path);assert hashlib.sha256(p.read_bytes()).hexdigest()==row.SHA256
 if row.Format=='png':
  with Image.open(p) as image:image.verify()
 else:
  result=subprocess.run(['pdfinfo',str(p)],text=True,capture_output=True,check=True)
  pages=int(re.search(r'^Pages:\s+(\d+)',result.stdout,re.M)[1]);assert pages==1
  pdf_checks.append(dict(Path=str(p),Pages=pages))
out=f/'FINAL_FIGURE_INDEX.csv';assert not out.exists();index.to_csv(out,index=False)
(f/'FINAL_FIGURE_QA.json').write_text(json.dumps(dict(
 ActiveComponents=folders,UniqueFigures=20,PNGFiles=20,PDFFiles=20,
 FigureHashesVerified=True,InputHashesUnchanged=True,PNGDecodeVerified=True,
 PDFOnePageVerified=pdf_checks,InputChecks=input_checks,
 VisualQA='Representative templates and both-domain EF PNGs inspected; captions, units, denominator and missing-reference display checked',
 StatisticsRecomputed=False,PhysicalCalibrationCertified=False,
 PreservedSupersededComponents=['reference','sensitivity'],
 MainFigureExecutionSource='provenance/executed_sources/24_summarize_population_r9.py',
 SupplementalFigureExecutionSource='pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/summarize_population_r9.py'),indent=2))
(f/'README.txt').write_text('Final figures: main/ (12 figures), reference_v2/ (6), sensitivity_v2/ (2).\nEach has a PNG and vector PDF, exact source-input hashes and a machine summary.\nFINAL_FIGURE_INDEX.csv lists the 40 active assets. reference/ and sensitivity/\nare preserved earlier rendering candidates; do not use them as final figures.\nAll primary measurements/statistics are read from 05_corrected_database.\nReference and nested-manifold inputs are the final 07 directories.\nNo new scientific inference or calibration selection occurs in this plotting stage.\nHistorical hKU and voltage are separate domains; physical mM is not certified.\n')
archive=r/'provenance/executed_sources/finalize_figure_index.py';assert not archive.exists();archive.write_bytes(Path(__file__).read_bytes())
print(json.dumps(dict(VerifiedAssets=len(index),UniqueFigures=20,PDFPages='ALL_ONE',InputsUnchanged=True)))
