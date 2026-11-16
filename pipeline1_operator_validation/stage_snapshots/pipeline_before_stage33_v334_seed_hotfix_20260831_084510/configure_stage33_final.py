#!/usr/bin/env python3
"""Generate machine-local Stage 3.3 quickcheck and publication configs safely.

Quickcheck and publication outputs are always distinct. Packaged templates are
read-only and are never modified in place.
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
from typing import Any

PATH_ALIASES = {
    "stage2": ("stage2_results", "stage2_root", "stage2_result_root"),
    "stage3": ("stage3_results", "stage3_root", "stage3_result_root"),
    "stage31_32": ("stage31_32_results", "stage31_32_root", "stage31_results", "stage32_results", "stage31_stage32_results"),
    "output": ("output_dir", "output_root", "stage33_results", "stage33_output_dir"),
}

def load(path: Path) -> dict:
    data=json.loads(path.read_text())
    if not isinstance(data,dict): raise SystemExit(f"Configuration is not a JSON object: {path}")
    return data

def normalize_key(key:str)->str:
    return ''.join(ch for ch in key.lower() if ch.isalnum() or ch=='_')

def replace(obj:Any,replacements:dict[str,str])->Any:
    if isinstance(obj,dict):
        out={}
        for key,value in obj.items():
            nk=normalize_key(key); selected=None
            for group,aliases in PATH_ALIASES.items():
                if any(normalize_key(a)==nk for a in aliases): selected=replacements.get(group); break
            if selected is None and isinstance(value,(dict,list)): out[key]=replace(value,replacements)
            elif selected is None: out[key]=value
            else: out[key]=selected
        return out
    if isinstance(obj,list): return [replace(x,replacements) for x in obj]
    return obj

def require_dir(path:Path,label:str)->Path:
    path=path.expanduser().resolve()
    if not path.is_dir(): raise SystemExit(f"{label} is not a directory: {path}")
    return path

def main()->int:
    ap=argparse.ArgumentParser()
    ap.add_argument('--pipeline-root',type=Path,default=Path('.'))
    ap.add_argument('--stage2-results',type=Path,required=True)
    ap.add_argument('--stage3-results',type=Path,required=True)
    ap.add_argument('--stage31-32-results',type=Path,required=True)
    ap.add_argument('--output-parent',type=Path,default=None,
                    help='Parent under which standard quickcheck/publication result directories are created.')
    ap.add_argument('--quick-output-dir',type=Path,default=None)
    ap.add_argument('--publication-output-dir',type=Path,default=None)
    ap.add_argument('--heavy-screen',type=Path,default=None)
    ap.add_argument('--quick-template',type=Path,default=Path('configs/stage33_quickcheck.json'))
    ap.add_argument('--publication-template',type=Path,default=Path('configs/stage33_publication.json'))
    ap.add_argument('--quick-config',type=Path,default=Path('configs/stage33_local_quickcheck.json'))
    ap.add_argument('--publication-config',type=Path,default=Path('configs/stage33_local_publication.json'))
    args=ap.parse_args()

    root=require_dir(args.pipeline_root,'pipeline root')
    s2=require_dir(args.stage2_results,'Stage-2 results')
    s3=require_dir(args.stage3_results,'Stage-3 results')
    s3132=require_dir(args.stage31_32_results,'Stage-3.1/3.2 results')

    if args.output_parent is not None:
        parent=args.output_parent.expanduser().resolve()
        qout_dir=(args.quick_output_dir or parent/'complete_data_top300_stage33_final_quickcheck').expanduser().resolve()
        pout_dir=(args.publication_output_dir or parent/'complete_data_top300_stage33_final_gate_aware_confirmation').expanduser().resolve()
    else:
        if args.quick_output_dir is None or args.publication_output_dir is None:
            raise SystemExit('Provide --output-parent or both --quick-output-dir and --publication-output-dir.')
        qout_dir=args.quick_output_dir.expanduser().resolve(); pout_dir=args.publication_output_dir.expanduser().resolve()
    if qout_dir == pout_dir:
        raise SystemExit('Quickcheck and publication output directories must be different.')
    upstream={s2.resolve(),s3.resolve(),s3132.resolve()}
    if qout_dir in upstream or pout_dir in upstream:
        raise SystemExit('A Stage-3.3 output directory must not equal an upstream result root.')

    heavy=args.heavy_screen.expanduser().resolve() if args.heavy_screen else None
    if heavy is None:
        hits=list(s3132.rglob('stage32_shared_operator_predictions_full_screen.csv.gz'))
        heavy=hits[0].resolve() if hits else None
    if heavy is None or not heavy.is_file():
        raise SystemExit('Stage-3.2 heavy full-screen file is required for the publication proposal prior.')

    qt=args.quick_template if args.quick_template.is_absolute() else root/args.quick_template
    pt=args.publication_template if args.publication_template.is_absolute() else root/args.publication_template
    if not qt.is_file() or not pt.is_file(): raise SystemExit('Could not locate Stage-3.3 config templates.')
    quick=replace(load(qt),{'stage2':str(s2),'stage3':str(s3),'stage31_32':str(s3132),'output':str(qout_dir)})
    publication=replace(load(pt),{'stage2':str(s2),'stage3':str(s3),'stage31_32':str(s3132),'output':str(pout_dir)})

    qc=args.quick_config if args.quick_config.is_absolute() else root/args.quick_config
    pc=args.publication_config if args.publication_config.is_absolute() else root/args.publication_config
    qc.parent.mkdir(parents=True,exist_ok=True); pc.parent.mkdir(parents=True,exist_ok=True)
    qc.write_text(json.dumps(quick,indent=2)+'\n'); pc.write_text(json.dumps(publication,indent=2)+'\n')

    print(f'Quickcheck config:   {qc}')
    print(f'Quickcheck output:   {qout_dir}')
    print(f'Publication config:  {pc}')
    print(f'Publication output:  {pout_dir}')
    print(f'Heavy screen:        {heavy}')
    print('LOCAL STAGE 3.3 CONFIGURATION: PASS')
    return 0

if __name__=='__main__': raise SystemExit(main())
