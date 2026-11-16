#!/usr/bin/env python3
"""Illustrate accepted 10-Hz/30-s cached source states without reprocessing.

Only saved arrays and frozen metadata/eligibility are read. This is not a
reproduction of filtered/drift-corrected feature-extraction traces.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

KEYS = ['Domain', 'Condition', 'ZT', 'AnimalID', 'Region', 'ProtocolID', 'Repeat']
COLORS = {'Control': '#2368a2', 'Epileptic': '#bd3e37'}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def array_sha(y):
    return hashlib.sha256(np.ascontiguousarray(y, dtype=float).tobytes()).hexdigest()


def aligned_visual_trace(t, y, onset, baseline):
    t, y = np.asarray(t, float), np.asarray(y, float)
    if t.ndim != 1 or t.shape != y.shape or len(t) < 2:
        raise ValueError('Invalid saved trace shape')
    if not (np.isfinite(t).all() and np.isfinite(y).all() and np.all(np.diff(t) > 0)
            and np.isfinite(onset) and np.isfinite(baseline)):
        raise ValueError('Invalid saved trace/time/baseline metadata')
    return t-onset, y-baseline


def source_display_offset(t, y, onset):
    """Display coordinate only; same frozen prestimulus-window convention."""
    start, end = max(0.,onset-20.), onset-1.
    mask=(np.asarray(t)>=start)&(np.asarray(t)<=end)
    if mask.sum()<20:
        raise ValueError('Insufficient cached samples in frozen prestimulus window')
    return float(np.median(np.asarray(y)[mask])),start,end


def common_visual_grid(traces, lo=-10., hi=150., step=.1):
    if not traces:
        return np.array([])
    start = max(lo, max(t[0] for t, _ in traces))
    end = min(hi, min(t[-1] for t, _ in traces))
    start, end = np.ceil(start/step)*step, np.floor(end/step)*step
    if end <= start:
        raise ValueError('No common observed time window')
    return np.arange(round((end-start)/step)+1)*step+start


def animal_first_curves(items, grid):
    """Equal weight per animal, never equal weight per pooled technical trace."""
    curves = {}
    for animal in sorted({a for a, _, _ in items}):
        selected = [(t,y) for a,t,y in items if a == animal]
        for t, _ in selected:
            if grid[0] < t[0]-1e-10 or grid[-1] > t[-1]+1e-10:
                raise ValueError('Visual interpolation cannot extrapolate')
        curves[animal] = np.mean([np.interp(grid, t, y) for t,y in selected], axis=0)
    return curves


def load_cache(row, frozen, opened, cache_hashes):
    if int(row.ZT) == 3:
        path = frozen/'01_population_extraction/R7_sources/selected_and_original_waveforms.npz'
        if row.Domain != 'HistoricalAppliedK':
            return None, None, '', '', 'NO_FROZEN_SELECTED_VOLTAGE_CACHE_FOR_ZT3_10HZ30'
        key = f"{row.AnimalID}__{row.PXPWave.split(':')[-1]}__selected"
    else:
        path = frozen/'01_population_extraction/animals'/row.AnimalID/'selected_waveforms.npz'
        key = f'{row.Domain}__{row.Region}__10Hz_30s__{int(row.Repeat)}'
    if not path.exists():
        return None, None, str(path), key, 'CACHE_FILE_MISSING'
    if path not in opened:
        opened[path] = np.load(path, allow_pickle=False)
        cache_hashes[path] = sha(path)
    archive = opened[path]
    if key not in archive:
        return None, None, str(path), key, 'CACHE_KEY_MISSING'
    y = np.asarray(archive[key], float)
    if array_sha(y) != row.SourceWaveSHA256:
        return None, None, str(path), key, 'CACHE_SOURCE_SHA_MISMATCH_NO_FALLBACK'
    if key+'__time' in archive:
        t = np.asarray(archive[key+'__time'], float)
        time_status = 'CACHED_TIME_ARRAY'
    elif int(row.ZT) == 3:
        # The selected R7 array cache does not save a separate time array.
        # Reconstruct its uniform axis only from the exact frozen metadata.
        t = float(row.TraceStart_s)+np.arange(len(y))/float(row.SamplingHz)
        if not np.isclose(t[-1], float(row.TraceEnd_s), rtol=0, atol=1e-6):
            return None, None, str(path), key, 'FROZEN_UNIFORM_TIME_METADATA_MISMATCH'
        time_status = 'UNIFORM_AXIS_FROM_FROZEN_SAMPLING_START_END'
    else:
        return None, None, str(path), key, 'CACHE_TIME_ARRAY_MISSING'
    return t, y, str(path), key, time_status


def run(frozen, output):
    output.mkdir(parents=True, exist_ok=False)
    table = frozen/'05_corrected_database/trial_features.csv'
    gates = frozen/'05_corrected_database/per_trial_metric_eligibility.csv'
    animal_table = frozen/'05_corrected_database/animal_protocol_metrics.csv'
    trace = pd.read_csv(table, low_memory=False)
    trace = trace[trace.ProtocolID.eq('10Hz_30s')].copy()
    eligible = pd.read_csv(gates, low_memory=False)
    eligible = eligible[eligible.ProtocolID.eq('10Hz_30s') & eligible.Metric.eq('PeakAmplitude')]
    trace = trace.merge(eligible[KEYS+['Eligible','Reason']], on=KEYS, how='left', validate='one_to_one')
    if trace.Eligible.isna().any() or trace.duplicated(KEYS).any():
        raise ValueError('Missing/duplicate frozen peak-eligibility identity')
    opened, cache_hashes, items, ledger = {}, {}, {}, []
    try:
        for row in trace.itertuples(index=False):
            base = {k:getattr(row,k) for k in KEYS}
            rec = base | {'FrozenPeakEligible': bool(row.Eligible), 'FrozenPeakReason': row.Reason,
                          'FrozenSourceWaveSHA256': row.SourceWaveSHA256, 'PXPWave': row.PXPWave,
                          'SourceDecision': row.SourceDecision, 'PhysicalAdmission': False,
                          'IncludedInTableau': False}
            if not bool(row.Eligible):
                ledger.append(rec | {'TableauStatus':'FROZEN_PEAK_INELIGIBLE'})
                continue
            t,y,path,key,status = load_cache(row, frozen, opened, cache_hashes)
            rec.update(CacheFile=path, CacheKey=key, CacheStatus=status)
            if t is None:
                ledger.append(rec | {'TableauStatus':status})
                continue
            baseline_name = 'BaselineValue_hKU' if row.Domain == 'HistoricalAppliedK' else 'BaselineValue_sensorV'
            baseline = float(getattr(row, baseline_name))
            try:
                display_offset,start,end=source_display_offset(t,y,float(row.StimOnset_s))
                tx, visual = aligned_visual_trace(t,y,float(row.StimOnset_s),display_offset)
            except ValueError as exc:
                ledger.append(rec | {'TableauStatus':str(exc)})
                continue
            rec.update(TableauStatus='INCLUDED_EXACT_FROZEN_SOURCE_CACHE', IncludedInTableau=True,
                       VerifiedCacheWaveSHA256=array_sha(y), FrozenBaseline=baseline,
                       FrozenBaselineColumn=baseline_name, FrozenStimOnset_s=row.StimOnset_s,
                       FrozenBaselineCoordinate='POST_OPTIONAL_DETRENDING_NOT_SOURCE_OFFSET',
                       DisplayOnlySourcePrestimulusMedian=display_offset,
                       DisplayOffsetWindowStart_s=start,DisplayOffsetWindowEnd_s=end,
                       TimeFirstRelative_s=tx[0], TimeLastRelative_s=tx[-1], Samples=len(y))
            ledger.append(rec)
            panel = (row.Domain,int(row.ZT),row.Region,row.Condition)
            items.setdefault(panel,[]).append((row.AnimalID,tx,visual))
    finally:
        for archive in opened.values():
            archive.close()
    ledger = pd.DataFrame(ledger)
    ledger.to_csv(output/'WAVEFORM_TRIAL_COVERAGE.csv',index=False)
    curves_npz, counts, point_rows, figures = {}, [], [], []
    animal_metrics = pd.read_csv(animal_table,low_memory=False)
    peak = animal_metrics[animal_metrics.ProtocolID.eq('10Hz_30s') & animal_metrics.Metric.eq('PeakAmplitude')]
    for domain in ('HistoricalAppliedK','VoltagePXP'):
        fig, axes = plt.subplots(2,3,figsize=(13.2,7.3),sharex=True,sharey=True,layout='constrained')
        unit = 'hKU' if domain == 'HistoricalAppliedK' else 'V'
        for i,region in enumerate(('DH','VH')):
            for j,zt in enumerate((3,8,15)):
                ax=axes[i,j]
                panel_items = sum([items.get((domain,zt,region,c),[]) for c in COLORS],[])
                grid = common_visual_grid([(t,y) for _,t,y in panel_items])
                for condition,color in COLORS.items():
                    selected=items.get((domain,zt,region,condition),[])
                    original=peak[peak.Domain.eq(domain)&peak.ZT.eq(zt)&peak.Region.eq(region)&peak.Condition.eq(condition)]
                    available=animal_first_curves(selected,grid) if selected else {}
                    counts.append({'Domain':domain,'ZT':zt,'Region':region,'Condition':condition,
                                   'FrozenEligiblePeakAnimals':int(original.Eligible.sum()),
                                   'TableauAnimals':len(available),'TableauTechnicalTrials':len(selected),
                                   'CommonWindowStart_s':grid[0] if len(grid) else np.nan,
                                   'CommonWindowEnd_s':grid[-1] if len(grid) else np.nan,
                                   'VisualGridStep_s':.1,'Units':unit,
                                   'AnimalIDs':';'.join(available),'Uncertainty':'NONE; individual animals plus arithmetic animal mean'})
                    for animal,curve in available.items():
                        ax.plot(grid,curve,color=color,lw=.7,alpha=.25,rasterized=True)
                        key=f'{domain}__ZT{zt}__{region}__{condition}__{animal}'
                        curves_npz[key]=curve;curves_npz[key+'__time']=grid
                    if available:
                        center=np.mean(list(available.values()),axis=0)
                        ax.plot(grid,center,color=color,lw=2.3,label=f'{condition}: n={len(available)} animals')
                        for t,val in zip(grid,center):
                            point_rows.append({'Domain':domain,'ZT':zt,'Region':region,'Condition':condition,
                                               'TimeFromOnset_s':t,'AnimalMeanVisualResponse':val,'Units':unit,
                                               'NAnimals':len(available)})
                    else:
                        ax.plot([],[],color=color,lw=2,label=f'{condition}: n=0 cached animals')
                ax.axhline(0,color='#777777',lw=.5)
                ax.axvspan(0,30,color='#777777',alpha=.10,label='Train 0–30 s' if i==0 and j==0 else None)
                ax.set_title(f'{region} | ZT{zt}',fontsize=11)
                ax.legend(fontsize=7,loc='upper right',frameon=False)
                if not panel_items:
                    ax.text(.5,.40,'No eligible matched selected-wave cache\nFrozen scalar results remain available',
                            transform=ax.transAxes,ha='center',fontsize=9)
                if i==1:ax.set_xlabel('Time from frozen stimulus onset (s)')
                if j==0:ax.set_ylabel(f'Source state − prestimulus median ({unit})')
                ax.set_xlim(-10,150)
                ax.spines[['top','right']].set_visible(False)
        fig.suptitle(f'10 Hz × 30 s | {domain} | illustrative frozen source waveforms',fontsize=14)
        fig.supxlabel('Faint: each animal after averaging eligible technical trials; thick: arithmetic animal mean. No confidence bands.\n'
                      'Display-only source prestimulus median removed. No new filtering/drift fitting or metrics. hKU is not physical mM certification.',fontsize=8)
        for ext in ('png','pdf'):
            path=output/f'10Hz30_six_panel_{domain}.{ext}'
            fig.savefig(path,dpi=200,bbox_inches='tight',pad_inches=.12)
            figures.append({'Path':str(path.resolve()),'SHA256':sha(path),'Domain':domain,'ProtocolID':'10Hz_30s',
                            'PanelCount':6,'Units':unit,'CI':'NONE','DataSource':'WAVEFORM_TRIAL_COVERAGE.csv; WAVEFORM_GROUP_CENTERS.csv'})
        plt.close(fig)
    pd.DataFrame(counts).to_csv(output/'WAVEFORM_PANEL_ACTUAL_N.csv',index=False)
    pd.DataFrame(point_rows).to_csv(output/'WAVEFORM_GROUP_CENTERS.csv',index=False)
    np.savez_compressed(output/'WAVEFORM_ANIMAL_CURVES.npz',**curves_npz)
    inputs=[{'Path':str(p.resolve()),'SHA256':sha(p),'Role':'FROZEN_METADATA_OR_ELIGIBILITY'} for p in (table,gates,animal_table)]
    inputs += [{'Path':str(p.resolve()),'SHA256':s,'Role':'FROZEN_SELECTED_ARRAY_CACHE'} for p,s in cache_hashes.items()]
    inputs.append({'Path':str(Path(__file__).resolve()),'SHA256':sha(__file__),'Role':'EXECUTED_FIGURE_SCRIPT'})
    pd.DataFrame(inputs).to_csv(output/'INPUT_SHA256.csv',index=False)
    pd.DataFrame(figures).to_csv(output/'FIGURE_INDEX.csv',index=False)
    result={'Trials':len(ledger),'FrozenPeakEligibleTrials':int(ledger.FrozenPeakEligible.sum()),
            'ExactHashMatchedDisplayedTrials':int(ledger.IncludedInTableau.sum()),
            'DisplayStatuses':ledger.TableauStatus.value_counts().to_dict(),
            'ReadRawRecordings':False,'ProcessedFeatureTracesAvailable':False,
            'NewFilteringDriftCorrectionCalibrationOrFeatures':False,'VisualInterpolationStep_s':.1,
            'DisplayOnlyOffset':'SOURCE_PRESTIMULUS_MEDIAN_IN_FROZEN_BASELINE_WINDOW',
            'DisplayTimeWindow_s':[-10,150],'OriginalR9FiguresModified':False,'PhysicalCertification':False}
    (output/'STATUS.json').write_text(json.dumps(result,indent=2)+'\n')
    (output/'CAPTION.md').write_text(
        '# Frozen 10 Hz × 30 s waveform tableau\n\n'
        'The six panels are DH/VH rows and ZT3/ZT8/ZT15 columns; Control blue, Epileptic red. '
        'Each faint curve represents one animal, with its eligible technical trials averaged first; '
        'thick curves are equally weighted animal means. Legends give actual displayed biological n. '
        'Only frozen PeakAmplitude-eligible trials with exact SourceWaveSHA256-matched selected caches enter. '
        'The traces show the saved source state minus its prestimulus sample median in the existing frozen baseline-window '
        'convention (max(0,onset−20 s) through onset−1 s), aligned to frozen stimulus onset. This is a display-only offset; '
        'the frozen BaselineValue metadata are post optional detrending and are exported separately, never mistaken for '
        'the unprocessed source offset. '
        'The shaded 0–30 s interval is the stimulation train. A 0.1 s display grid uses linear interpolation '
        'only inside every displayed trace\'s observed time support; it is not a new analytical resampling or metric. '
        'Separate time arrays are used when present; ZT3 historical uniform axes are verified against frozen sampling/start/end metadata.\n\n'
        'These are illustrative source-state traces, not the unavailable cached filtered/drift-corrected feature traces. '
        'No new filtering, drift correction, waveform transformation or calibration was applied; therefore visual peaks '
        'need not equal filtered frozen feature peaks. No trace normalization, trial gain tuning, peak alignment, '
        'confidence band or biological prediction interval is shown. Historical hKU does not establish physical mM.\n\n'
        'The R9 R7 reuse cache does not contain ordinary ZT3 selected voltage arrays for this protocol. '
        'Those panels explicitly report missing cache coverage, while the frozen voltage scalar metrics remain valid. '
        'No source was reopened or substituted to fill a missing cache. See the trial coverage and panel n tables '
        'for every inclusion and omission; source/cache hashes are exported.\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--frozen',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();run(args.frozen,args.output)
