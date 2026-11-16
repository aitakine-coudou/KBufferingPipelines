#!/usr/bin/env python3
"""Create a read-only reporting archive. Excludes huge ODE checkpoints by default.
No deletes, writes to pipeline, resimulation, package installation or code imports.
"""
import argparse,csv,hashlib,json,os,zipfile,io
from pathlib import Path

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--stage33',required=True,type=Path);p.add_argument('--stage338',type=Path);p.add_argument('--pipeline',type=Path);p.add_argument('--output',required=True,type=Path);p.add_argument('--include-trajectories',action='store_true');p.add_argument('--max-file-mb',type=float,default=64);a=p.parse_args()
 out=a.output.expanduser().resolve()
 if out.exists():raise ValueError('Refusing to overwrite archive')
 if a.max_file_mb<=0:raise ValueError('--max-file-mb must be positive')
 for candidate in [a.stage33,a.stage338,a.pipeline]:
  if candidate is not None:
   source=candidate.expanduser().resolve(strict=True)
   if source==out or source in out.parents:raise ValueError('Write the archive outside the input pipeline/results roots')
 out.parent.mkdir(parents=True,exist_ok=True)
 roots={'stage33_results':a.stage33,'stage338_results':a.stage338,'pipeline_code':a.pipeline};manifest=[]
 with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
  for tag,path in roots.items():
   if path is None:continue
   root=path.expanduser().resolve(strict=True)
   for f in sorted(root.rglob('*')):
    if not f.is_file() or f.is_symlink():continue
    rel=f.relative_to(root)
    if any(v in rel.parts for v in ['checkpoints','cache','jobs','__pycache__','.git','.venv','figures','figures_stage3_to_stage32_complete']):continue
    allowed=f.name.endswith(('.csv','.csv.gz','.json','.md','.txt','.npz')) or (tag=='pipeline_code' and f.suffix=='.py')
    if not allowed:continue
    reason=''
    if not a.include_trajectories and ('trajector' in f.name.lower() or 'downsampled_traces' in f.name.lower()):reason='trajectory_opt_in_required'
    if f.stat().st_size>a.max_file_mb*(1<<20):reason='size_limit'
    rec={'archive_path':str(Path(tag)/rel),'bytes':f.stat().st_size,'status':reason or 'included'}
    if not reason:rec['sha256']=sha(f);z.write(f,rec['archive_path'])
    manifest.append(rec)
  z.writestr('collection_manifest.json',json.dumps(manifest,indent=2))
  z.writestr('README.txt','Read-only report inputs. Excluded checkpoints are not needed for aggregate plotting. Missing sequential tables are not negative outcomes. Review collection_manifest.json for size-limited or excluded files.\n')
 print(json.dumps({'archive':str(out),'included_files':sum(v['status']=='included' for v in manifest),'skipped_files':sum(v['status']!='included' for v in manifest),'sha256':sha(out)},indent=2))
if __name__=='__main__':main()
