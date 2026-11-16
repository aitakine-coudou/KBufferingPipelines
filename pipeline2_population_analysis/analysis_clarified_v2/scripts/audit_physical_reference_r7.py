#!/usr/bin/env python3
"""Bounded K1 numerical processing/version/reference checks, no mM admission."""
from pathlib import Path
import argparse,json,sys,hashlib
import numpy as np,pandas as pd,pyabf
from scipy.signal import correlate
ROOT=Path(__file__).resolve().parents[3];BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';sys.path.insert(0,str(BASE/'src'))
from kbuffer_full.local_trace import PatchMasterFile
from verify_231003_acquisition_mapping import export_filter


def main():
 ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();out=args.output;out.mkdir(exist_ok=False)
 folder=ROOT/'Kabeer_data/Control Experiment/ZT3/231003';cal=folder/'calibration';names=['23o03000.abf','23o03000_reduced_1.abf','23o03000_reduced_1.bak'];a,b,c=[pyabf.ABF(cal/n) for n in names];N=b.data.shape[1];original=a.data.astype(float);reduced=b.data.astype(float);backup=c.data.astype(float);t=b.sweepX;raw=original[:,:N*100].reshape(3,N,100).mean(axis=2)
 old=BASE/'runs/pipeline2_231003_calibration_r5_20261015T155936Z/02_chain';s=pd.read_csv(old/'RLT_statistics_recovered.csv');fitpoints=pd.read_csv(old/'RLT_fit_points_recovered.csv');checks=[];inputhash=[]
 for f in [cal/n for n in names]+[cal/'K1 231002.rlt']:
  inputhash.append(dict(Path=str(f),SHA256=hashlib.sha256(f.read_bytes()).hexdigest()))
 for i in [0,2]:
  e=raw[i]-reduced[i];checks.append(dict(Check='FORWARD_100_SAMPLE_MEAN_200Hz_TO_2Hz',Channel=b.adcNames[i],TrainingChannel=i==2,MaximumError_mV=float(np.max(abs(e))),RMSE_mV=float(np.sqrt(np.mean(e*e))),Samples=N,PhysicalCalibrationCertified=False))
 pd.DataFrame(checks).to_csv(out/'independent_reduction_channel_checks.csv',index=False)
 # Train drift mappings outside all RLT windows, then hold out every matched window.
 inwindow=np.zeros(N,bool)
 for w in s.itertuples():inwindow|=(t>=w.WindowStart_s)&(t<=w.WindowEnd_s)
 train=(~inwindow)&(np.arange(N)%2==0);X=np.c_[np.ones(N),t];maps=[];predictions={}
 for name,target in [('Reduced',reduced[1]),('Backup',backup[1])]:
  cf=np.linalg.lstsq(X[train],target[train]-raw[1,train],rcond=None)[0];e=target-(raw[1]+X@cf);predictions[name]=raw[1]+X@cf
  maps.append(dict(Version=name,Offset_mV=cf[0],Slope_mV_per_s=cf[1],TrainingSamples=int(train.sum()),HeldOutWindowSamples=int(inwindow.sum()),TrainingRMSE_mV=float(np.sqrt(np.mean(e[train]**2))),HeldOutWindowRMSE_mV=float(np.sqrt(np.mean(e[inwindow]**2))),MaximumError_mV=float(np.max(abs(e))),FitUsesConcentrations=False,PhysicalCalibrationCertified=False))
 pd.DataFrame(maps).to_csv(out/'Kraw_version_drift_mappings.csv',index=False)
 tags=list(zip(a.tagTimesSec,a.tagComments));rows=[]
 for w in s.itertuples():
  mask=(t>=w.WindowStart_s)&(t<=w.WindowEnd_s);o=raw[1,mask].mean();bb=backup[1,mask].mean();rr=reduced[1,mask].mean();earlier=[(float(q),z) for q,z in tags if q<=w.WindowStart_s];later=[(float(q),z) for q,z in tags if q>=w.WindowEnd_s]
  f=fitpoints[fitpoints.RLTRow.eq(w.RLTRow)];label=float(f.RecordedFitConcentration.iloc[0]) if len(f) else np.nan
  rows.append(dict(RLTRow=w.RLTRow,Start_s=w.WindowStart_s,Stop_s=w.WindowEnd_s,RLTMean_mV=w.RLTMean_mV,OriginalBlockMean_mV=o,ReducedMean_mV=rr,BackupMean_mV=bb,RLTMinusOriginalBlock_mV=w.RLTMean_mV-o,RLTMinusBackup_mV=w.RLTMean_mV-bb,MatchesNumericalState='ORIGINAL_FORWARD_BLOCK_MEAN' if w.RLTRow in [1,3,4,5,6,7,8] else 'BACKUP_DRIFT_EDITED_STATE',RecordedConcentrationLabel=label,PreviousTag=repr(earlier[-1]) if earlier else '',NextTag=repr(later[0]) if later else '',SolutionDefinitionConfirmed=False))
 pd.DataFrame(rows).to_csv(out/'RLT_processing_states_and_solution_labels.csv',index=False)
 # Differential channel-role test uses only recorded stable voltage windows.
 role=[]
 for w in s[s.RLTRow.isin([1,3,4,5,6,7,8])].itertuples():
  mask=(a.sweepX>=w.WindowStart_s)&(a.sweepX<=w.WindowEnd_s);means=original[:,mask].mean(axis=1);role.append(dict(RLTRow=w.RLTRow,Kext_mV=means[0],Kraw_mV=means[1],Kref_mV=means[2],Train=w.RLTRow in [1,4,6,8]))
 roles=pd.DataFrame(role);offset=float((roles[roles.Train].Kext_mV-roles[roles.Train].Kraw_mV+roles[roles.Train].Kref_mV).mean());roles['PredictedDifferential_mV']=roles.Kraw_mV-roles.Kref_mV+offset;roles['Residual_mV']=roles.Kext_mV-roles.PredictedDifferential_mV;roles['Mapping']='Kext approximately Kraw-Kref+common offset; fixed gains +1,-1; voltage only';roles.to_csv(out/'differential_channel_role_holdout.csv',index=False)
 # Experimental Kext->DAT check: fixed mV/V gain, one clock anchor per region,
 # then only recorded DAT elapsed-time differences for all held-out protocols.
 comparisons=[];anchors=[];mapping={6:('10Hz_10s',1),8:('10Hz_30s',1),12:('10Hz_10s',2),14:('10Hz_30s',2),16:('5Hz_20s',1),18:('2.5Hz_40s',1),20:('5Hz_20s',2),22:('2.5Hz_40s',2)}
 for region,abfname,datname,tag in [('VH','23o03001.abf','slice1_VHC.dat',1162.24),('DH','23o03002.abf','slice2_DHC.dat',1222.784)]:
  path=folder/abfname;abf=pyabf.ABF(path,loadData=False);ch=abf.adcNames.index('Kext');assert abf.adcUnits[ch]=='mV' and abf.dataRate==1000;rawabf=np.memmap(path,mode='r',dtype='<i2',offset=abf._dataSection._byteStart,shape=(abf._dataSection._entryCount//abf.channelCount,abf.channelCount))
  records={}
  with PatchMasterFile(folder/datname) as dat:
   for se in dat[0]:
    count=int(se.hd['SeSeriesCount'])
    if count in mapping:
     tr=se[0][1];assert tr.value_unit()=='V' and tr.hd['TrAdcChannel']==3;records[count]=(tr.values(),float(se.hd['SeTime']))
  target=records[8][0];start=max(0.,tag-30-90);start=round(start*1000)/1000;count=len(target)+18000;i=int(round(start*1000));chunk=np.asarray(rawabf[i:i+count*10,ch],float)*abf._dataGain[ch]+abf._dataOffset[ch];candidate=chunk.reshape(-1,10).mean(axis=1)/1000
  # Correlate voltage derivatives to locate one clock offset. Neither amplitude
  # nor an electrode gain is fitted, and no K or Excel target enters.
  aa=np.diff(export_filter(target));bb=np.diff(export_filter(candidate));corr=correlate(bb,aa,mode='valid',method='fft');norm=np.sqrt(np.convolve(bb*bb,np.ones(len(aa)),mode='valid')*np.dot(aa,aa));score=corr/np.maximum(norm,1e-30);lag=int(np.argmax(score));anchor=start+lag/100;clock_anchor=records[8][1]
  anchors.append(dict(Region=region,TrainingProtocol='10Hz30_repeat1',ABFAnchorStart_s=anchor,DATAnchorSeTime=clock_anchor,DerivativeCorrelation=float(score[lag]),UnitGain_mV_to_V=.001,NoPerTrialClockFit=True))
  for cnt,(v,when) in records.items():
   predstart=anchor+(when-clock_anchor);i=int(round(predstart*1000));i-=i%10;N=len(v);chunk=np.asarray(rawabf[i:i+N*10,ch],float)*abf._dataGain[ch]+abf._dataOffset[ch];x=chunk.reshape(-1,10).mean(axis=1)/1000;y=v
   e=x-y;base=(np.arange(N)/100>=10)&(np.arange(N)/100<=29);dx=x-np.median(x[base]);dy=y-np.median(y[base]);ee=dx-dy;corr=float(np.corrcoef(export_filter(x),export_filter(y))[0,1]);comparisons.append(dict(Region=region,SeriesCount=cnt,ProtocolID=mapping[cnt][0],Repeat=mapping[cnt][1],Role='CLOCK_ANCHOR' if cnt==8 else 'HELD_OUT_RECORDED_DAT_CLOCK',ABFStart_s=i/1000,FixedABFUnitGain=.001,RawVoltageRMSE_V=float(np.sqrt(np.mean(e*e))),BaselineRelativeRMSE_V=float(np.sqrt(np.mean(ee*ee))),VoltageCorrelation=corr,ABF_ADC=abf._adcSection.nADCNum[ch],DAT_ADC=3,NoGainFit=True,PhysicalCalibrationCertified=False))
  inputhash.extend(dict(Path=str(folder/f),SHA256=hashlib.sha256((folder/f).read_bytes()).hexdigest()) for f in [abfname,datname]);del rawabf
 pd.DataFrame(anchors).to_csv(out/'experimental_clock_anchors.csv',index=False);pd.DataFrame(comparisons).to_csv(out/'experimental_ABF_DAT_held_out_voltage_checks.csv',index=False);pd.DataFrame(inputhash).to_csv(out/'input_sha256.csv',index=False)
 print(pd.DataFrame(maps).to_string(index=False));print(pd.DataFrame(anchors).to_string(index=False));print(pd.DataFrame(comparisons)[['Region','SeriesCount','Role','RawVoltageRMSE_V','BaselineRelativeRMSE_V','VoltageCorrelation']].to_string(index=False));print('Differential held-out RMSE mV',np.sqrt(np.mean(roles.loc[~roles.Train,'Residual_mV']**2)))
if __name__=='__main__':main()
