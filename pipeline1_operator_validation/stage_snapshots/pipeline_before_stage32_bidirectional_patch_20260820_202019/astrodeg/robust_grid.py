from __future__ import annotations
from pathlib import Path
import json, multiprocessing as mp, os, pickle, tempfile, traceback
import pandas as pd
from .operators import OperatorGridConfig, operator_grid_rows, run_operator_scan


def _operator_chunk_worker(base_record, registry_path, target_condition, cfg_dict, grid_records, dt_ms, output_path):
    try:
        with open(registry_path,'rb') as f: registry=pickle.load(f)
        cfg=OperatorGridConfig(**cfg_dict)
        grid=pd.DataFrame(grid_records)
        out=run_operator_scan(pd.DataFrame([base_record]),registry,target_condition,cfg,dt_ms=dt_ms,timeout_s=0,safe_integrator=False,grid_override=grid)
        out.to_pickle(output_path)
    except Exception as exc:
        Path(output_path+'.err').write_text(traceback.format_exc())


def _hard_timeout_rows(base_record,target_condition,grid,error='hard_process_timeout'):
    cid=base_record.get('configuration_id',f"{base_record.get('db_file','')}_trial{int(base_record.get('trial_number',-1))}")
    rows=[]
    for _,op in grid.iterrows():
        rows.append({'configuration_id':cid,'db_file':base_record.get('db_file',''),'source_current_na':int(base_record.get('current_na',-1)),'target_current_na':int(base_record.get('current_na',-1)),'target_condition':target_condition,'base_objective':base_record.get('objective'),'simulation_ok':False,'error':error,'regional_acceptance_class':'simulation_failed',**op.to_dict()})
    return pd.DataFrame(rows)


def run_operator_scan_chunked(base_rows, registry_path, target_condition, cfg:OperatorGridConfig, dt_ms=50.0, initial_chunk_size=50, chunk_timeout_s=45.0, min_chunk_size=1, work_dir=None, progress=True):
    """Run an operator grid with OS-level hard timeouts and recursive chunk splitting.

    ODEPACK can occasionally remain inside a stiff C/Fortran solve and ignore Python
    alarms. This runner isolates grid chunks in child processes. A timed-out chunk is
    bisected until the pathological point is isolated and recorded as a failed
    simulation rather than blocking the complete publication run.
    """
    registry_path=str(registry_path);work=Path(work_dir or tempfile.mkdtemp(prefix='astrodeg_grid_'));work.mkdir(parents=True,exist_ok=True)
    full_grid=operator_grid_rows(cfg,target_condition).reset_index(drop=True)
    all_results=[]
    for bi,(_,base) in enumerate(base_rows.iterrows(),1):
        base_record=base.to_dict();pending=[]
        for start in range(0,len(full_grid),int(initial_chunk_size)):
            pending.append(full_grid.iloc[start:start+int(initial_chunk_size)].copy())
        done=0
        while pending:
            grid=pending.pop(0);token=f"b{bi}_{done}_{os.getpid()}_{len(grid)}";op=work/f'{token}.pkl'
            proc=mp.Process(target=_operator_chunk_worker,args=(base_record,registry_path,target_condition,cfg.__dict__,grid.to_dict('records'),float(dt_ms),str(op)))
            proc.start();proc.join(float(chunk_timeout_s))
            if proc.is_alive():
                proc.terminate();proc.join(1)
                if proc.is_alive():
                    proc.kill();proc.join(1)
                if len(grid)>int(min_chunk_size):
                    mid=len(grid)//2;pending.insert(0,grid.iloc[mid:].copy());pending.insert(0,grid.iloc[:mid].copy())
                else:
                    all_results.append(_hard_timeout_rows(base_record,target_condition,grid));done+=len(grid)
            elif op.exists():
                all_results.append(pd.read_pickle(op));done+=len(grid);op.unlink(missing_ok=True)
            else:
                err=Path(str(op)+'.err');msg=err.read_text()[-2000:] if err.exists() else f'worker_exit_{proc.exitcode}'
                if len(grid)>int(min_chunk_size):
                    mid=len(grid)//2;pending.insert(0,grid.iloc[mid:].copy());pending.insert(0,grid.iloc[:mid].copy())
                else:
                    all_results.append(_hard_timeout_rows(base_record,target_condition,grid,error=msg));done+=len(grid)
            if progress and done and (done%25==0 or done==len(full_grid)):
                print(f'{target_condition} source {bi}/{len(base_rows)}: {done}/{len(full_grid)} grid points',flush=True)
    return pd.concat(all_results,ignore_index=True) if all_results else pd.DataFrame()

from .operators import stimulation_task_grid, run_stimulation_task_table

def _stimulation_chunk_worker(base_record, registry_path, task_records, dt_ms, output_path):
    try:
        with open(registry_path,'rb') as f: registry=pickle.load(f)
        out=run_stimulation_task_table(base_record,registry,pd.DataFrame(task_records),dt_ms=float(dt_ms))
        out.to_pickle(output_path)
    except Exception:
        Path(output_path+'.err').write_text(traceback.format_exc())

def _hard_timeout_stim_rows(base_record,tasks,error='hard_process_timeout'):
    cid=base_record.get('configuration_id',f"{base_record.get('db_file','')}_trial{int(base_record.get('trial_number',-1))}");exp=str(base_record.get('experiment','CONTROL')).upper();src=int(base_record.get('current_na',-1));rows=[]
    for _,t in tasks.iterrows():rows.append({'configuration_id':cid,'db_file':base_record.get('db_file',''),'condition':exp,'source_current_na':src,'target_current_na':int(t.target_current_na),'Kbath_middle_mM':float(t.Kbath_middle_mM),'epsilon_effective_stim':float(t.epsilon_effective_stim),'simulation_ok':False,'error':error,'regional_acceptance_class':'simulation_failed'})
    return pd.DataFrame(rows)

def run_stimulation_scan_chunked(base_rows,registry_path,epsilon_grids,dt_ms=50.0,kbath_half_width_mM=1.0,kbath_n=5,initial_chunk_size=25,chunk_timeout_s=15.0,min_chunk_size=1,work_dir=None,progress=True):
    registry_path=str(registry_path);work=Path(work_dir or tempfile.mkdtemp(prefix='astrodeg_stim_'));work.mkdir(parents=True,exist_ok=True);all_results=[]
    for bi,(_,base) in enumerate(base_rows.iterrows(),1):
        br=base.to_dict();tasks=stimulation_task_grid(str(base.experiment),epsilon_grids,kbath_half_width_mM,kbath_n).reset_index(drop=True);pending=[tasks.iloc[i:i+int(initial_chunk_size)].copy() for i in range(0,len(tasks),int(initial_chunk_size))];done=0
        while pending:
            task=pending.pop(0);token=f"s{bi}_{done}_{os.getpid()}_{len(task)}";op=work/f'{token}.pkl';proc=mp.Process(target=_stimulation_chunk_worker,args=(br,registry_path,task.to_dict('records'),float(dt_ms),str(op)));proc.start();proc.join(float(chunk_timeout_s))
            if proc.is_alive():
                proc.terminate();proc.join(1)
                if proc.is_alive():proc.kill();proc.join(1)
                if len(task)>int(min_chunk_size):
                    mid=len(task)//2;pending.insert(0,task.iloc[mid:].copy());pending.insert(0,task.iloc[:mid].copy())
                else:all_results.append(_hard_timeout_stim_rows(br,task));done+=len(task)
            elif op.exists():all_results.append(pd.read_pickle(op));done+=len(task);op.unlink(missing_ok=True)
            else:
                err=Path(str(op)+'.err');msg=err.read_text()[-2000:] if err.exists() else f'worker_exit_{proc.exitcode}'
                if len(task)>int(min_chunk_size):
                    mid=len(task)//2;pending.insert(0,task.iloc[mid:].copy());pending.insert(0,task.iloc[:mid].copy())
                else:all_results.append(_hard_timeout_stim_rows(br,task,error=msg));done+=len(task)
            if progress and done and (done%50==0 or done==len(tasks)):print(f'stim source {bi}/{len(base_rows)}: {done}/{len(tasks)}',flush=True)
    return pd.concat(all_results,ignore_index=True) if all_results else pd.DataFrame()
