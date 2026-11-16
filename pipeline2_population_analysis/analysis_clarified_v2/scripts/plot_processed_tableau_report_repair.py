#!/usr/bin/env python3
"""Plot actual processed responses, with animal-first weighting and a ledger."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from plot_frozen_waveform_tableau_r9a import common_visual_grid,animal_first_curves

REGION_COLORS={'DH':'#226b9c','VH':'#d45b2e'}
KEYS=['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Repeat']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def checked_bool(value):
    if not isinstance(value,(bool,np.bool_)):raise ValueError(f'Unknown/noncanonical Boolean {value!r}')
    return bool(value)

def run(waveforms,frozen,output):
    output.mkdir(parents=True,exist_ok=False)
    path=waveforms/'PROCESSED_WAVEFORM_TRIAL_MANIFEST.csv';m=pd.read_csv(path,low_memory=False)
    m=m[m.ProtocolID.eq('10Hz_30s')].copy()
    if len(m)!=352 or m.duplicated(KEYS).any():raise ValueError('Expected exact352 unique frozen10Hz30 trial identities')
    items={};trial_ledger=[]
    for row in m.to_dict('records'):
        eligible=checked_bool(row['MeasurementEligible']);ready=checked_bool(row['PlotDataReady']);exists=checked_bool(row['ProcessedExportExists'])
        used=eligible and ready
        if used:
            p=Path(row['ExportNPZ']);assert p.is_file()
            with np.load(p,allow_pickle=False) as z:t=z['time_from_stimulus_onset'];y=z['processed_response']
            if not np.isfinite(y).all():raise ValueError('Nonfinite processed response')
            key=(row['Domain'],row['Condition'],int(row['ZT']),row['Region'])
            items.setdefault(key,[]).append((row['AnimalID'],t,y))
        rec={k:row[k] for k in KEYS};rec.update(FigureID='processed_tableau_'+row['Domain'],PanelID=f"{row['Condition']}__ZT{row['ZT']}",
          Metric='PROCESSED_RESPONSE_PEAK_ELIGIBLE_TRIAL',Units='hKU' if row['Domain']=='HistoricalAppliedK' else 'V',
          SourceExists=checked_bool(row['OriginalSourceExists']),MeasurementEligible=eligible,ProcessedWaveformOrExportExists=exists,
          ExportType='ACTUAL_FULL_RATE_PROCESSED_WAVEFORM',Plotted=used,ExpectedInFigure=True,
          OmissionCategory='' if used else row.get('OmissionCategory','CACHE_OR_EXPORT_MISSING'),
          ExactReason='' if used else str(row.get('OmissionDetail',''))+'; '+str(row.get('FrozenEligibilityReason',''))+'; '+str(row.get('SourceDecision','')),
          InputTable=str(path.resolve()),InputSHA256=sha(path),ExportNPZ=row.get('ExportNPZ',''),ExportNPZSHA256=row.get('ExportNPZSHA256',''),
          SourceFile=row['PXPFile'],PXPWave=row['PXPWave'],SourceWaveSHA256=row['SourceWaveSHA256'],ConfigJSON=row.get('ConfigJSON',''),PhysicalAdmission=False)
        trial_ledger.append(rec)
    curves={};counts=[];centers=[];animal_ledger=[];figures=[]
    apath=frozen/'05_corrected_database/animal_protocol_metrics.csv'
    animal=pd.read_csv(apath,low_memory=False);animal=animal[animal.ProtocolID.eq('10Hz_30s')&animal.Metric.eq('PeakAmplitude')]
    for domain in ['HistoricalAppliedK','VoltagePXP']:
        fig,axes=plt.subplots(2,3,figsize=(15.2,9.0),sharex=True,layout='constrained')
        units='hKU' if domain=='HistoricalAppliedK' else 'V'
        for i,condition in enumerate(['Control','Epileptic']):
            for j,zt in enumerate([3,8,15]):
                ax=axes[i,j];pooled=sum([items.get((domain,condition,zt,r),[]) for r in REGION_COLORS],[])
                grid=common_visual_grid([(t,y) for _,t,y in pooled])
                for region,color in REGION_COLORS.items():
                    selected=items.get((domain,condition,zt,region),[])
                    available=animal_first_curves(selected,grid) if selected else {}
                    q=animal[animal.Domain.eq(domain)&animal.Condition.eq(condition)&animal.ZT.eq(zt)&animal.Region.eq(region)]
                    counts.append(dict(Domain=domain,Condition=condition,ZT=zt,Region=region,NWaveformAnimals=len(available),
                      NWaveformTrials=len(selected),FrozenPeakEligibleAnimals=int(q.Eligible.sum()),AnimalIDs=';'.join(available),
                      WindowStart_s=grid[0] if len(grid) else np.nan,WindowEnd_s=grid[-1] if len(grid) else np.nan,
                      Aggregation='ARITHMETIC_TECHNICAL_MEAN_THEN_EQUAL_ANIMAL_MEAN',Units=units))
                    for name,curve in available.items():
                        ax.plot(grid,curve,color=color,alpha=.24,lw=.7,rasterized=True)
                        key=f'{domain}__{condition}__ZT{zt}__{region}__{name}'
                        curves[key]=curve;curves[key+'__time']=grid
                    for row in q.to_dict('records'):
                        name=row['AnimalID'];included=name in available
                        technical=[r for r in trial_ledger if r['Domain']==domain and r['AnimalID']==name and r['Region']==region]
                        omissions=[str(r['ExactReason']) for r in technical if not r['Plotted']]
                        animal_ledger.append(dict(FigureID='processed_tableau_'+domain,PanelID=f'{condition}__ZT{zt}',Domain=domain,Condition=condition,ZT=zt,AnimalID=name,Region=region,
                          ProtocolID='10Hz_30s',Metric='ANIMAL_MEAN_PROCESSED_RESPONSE',Units=units,SourceExists=any(r['SourceExists'] for r in technical),
                          MeasurementEligible=checked_bool(row['Eligible']),ProcessedWaveformOrExportExists=included,ExportType='ACTUAL_ANIMAL_MEAN_PROCESSED_WAVEFORM',
                          Plotted=included,ExpectedInFigure=True,OmissionCategory='' if included else next((r['OmissionCategory'] for r in technical if r['OmissionCategory']),'CACHE_OR_EXPORT_MISSING'),
                          ExactReason='' if included else ';'.join(omissions),NTrials=sum(r['Plotted'] for r in technical),RepeatIDsUsed=';'.join(str(r['Repeat']) for r in technical if r['Plotted']),
                          InputTable=str(path.resolve()),InputSHA256=sha(path),PhysicalAdmission=False))
                    if available:
                        center=np.mean(list(available.values()),axis=0)
                        ax.plot(grid,center,color=color,lw=2.3,label=f'{region}: n={len(available)} animals, {len(selected)} trials')
                        centers.extend(dict(Domain=domain,Condition=condition,ZT=zt,Region=region,TimeFromOnset_s=t,MeanProcessedResponse=y,NAnimals=len(available),Units=units) for t,y in zip(grid,center))
                    else:ax.plot([],[],color=color,label=f'{region}: n=0 eligible exported animals')
                ax.axvspan(0,30,color='#777777',alpha=.12);ax.axvline(0,color='#555555',lw=.5);ax.axhline(0,color='#888888',lw=.5)
                ax.set_title(f"{'Pilocarpine' if condition=='Epileptic' else condition} | ZT{zt}",fontsize=12)
                ax.set_xlim(-10,150);ax.legend(fontsize=7.5,frameon=False,loc='upper right');ax.spines[['top','right']].set_visible(False)
                ax.set_ylabel(f'Processed baseline-relative response ({units})')
                if i==1:ax.set_xlabel('Time from stimulation onset (s)')
        caption=('Actual frozen processing: onset-aligned 10Hz/30s; shaded train 0-30s. Thin curves: individual animals after eligible technical means; thick: equal-animal arithmetic mean. Panel-specific vertical scales. '
          'No CI bands. Display interpolation0.1s on common observed support; full-rate processed trial vectors exported. '
          +('hKU denotes reconstructed historical K units; independently physical mM/resting K are not certified.' if domain=='HistoricalAppliedK' else 'Sensor voltage; cross-sensor amplitude comparability remains qualified.'))
        fig.suptitle(('Reconstructed historical K' if domain=='HistoricalAppliedK' else 'Voltage supplement')+' | actual processed 10Hz/30s responses',fontsize=15)
        fig.supxlabel('Thin: animal technical mean; thick: equal-animal group mean. Shading: stimulation 0-30s. Panel-specific vertical scales; waveform-specific biological n.\n'+('hKU: historical K transformation, not independently certified physical mM.' if domain=='HistoricalAppliedK' else 'Voltage domain; sensor-amplitude comparability qualified.'),fontsize=8.5)
        name='processed_tableau_'+domain
        for ext in ['png','pdf']:fig.savefig(output/(name+'.'+ext),dpi=200,bbox_inches='tight')
        plt.close(fig)
        figures.append(dict(FigureID=name,Domain=domain,Placement='MAIN' if domain=='HistoricalAppliedK' else 'SUPPLEMENT',PDF=str((output/(name+'.pdf')).resolve()),PNG=str((output/(name+'.png')).resolve()),Caption=caption))
    pd.DataFrame(trial_ledger).to_csv(output/'WAVEFORM_TRIAL_LEDGER.csv',index=False)
    pd.DataFrame(animal_ledger).to_csv(output/'FIGURE_DATA_LEDGER.csv',index=False)
    pd.DataFrame(counts).to_csv(output/'WAVEFORM_PANEL_ACTUAL_N.csv',index=False)
    pd.DataFrame(centers).to_csv(output/'WAVEFORM_GROUP_CENTERS.csv',index=False)
    np.savez_compressed(output/'WAVEFORM_ANIMAL_CURVES.npz',**curves)
    pd.DataFrame(figures).to_csv(output/'FIGURE_MANIFEST.csv',index=False)
    summary=dict(Trials=len(trial_ledger),DisplayedTrials=sum(r['Plotted'] for r in trial_ledger),ExpectedAnimalRegions=len(animal_ledger),DisplayedAnimalRegions=sum(r['Plotted'] for r in animal_ledger),
      EqualAnimalWeighting=True,MedianOnlySourceDisplay=False,HistoricalSmoothingReapplied=False,InputManifestSHA256=sha(path))
    (output/'STATUS.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary))
def main():
    p=argparse.ArgumentParser();p.add_argument('--waveforms',type=Path,required=True);p.add_argument('--r9',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.waveforms,a.r9,a.output)
if __name__=='__main__':main()
