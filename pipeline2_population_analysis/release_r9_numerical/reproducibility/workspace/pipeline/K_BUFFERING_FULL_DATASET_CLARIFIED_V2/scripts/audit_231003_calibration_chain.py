#!/usr/bin/env python3
"""Bounded recovery of the supplied 231003 K1 chain, without physical guesses.

The RLT layout below is pinned to one content hash and independently checked
against its recorded labels and redundant numerical vectors. It is not a
universal RLT decoder. String/pointer cells are never treated as measurements.
No concentration feature is exported until the physical evidence is complete.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import struct
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.pipeline import read_pxp_selected
from kbuffer_full.local_trace import PatchMasterFile
from kbuffer_full.protocols import WaveKey
from kbuffer_full.calibration_contract import evaluate_expression
from extract_dat_primary_protocols import binomial100

FOLDER = ROOT / 'Kabeer_data/Control Experiment/ZT3/231003'
ANIMAL = 'Control_ZT3_231003'
RLT_SHA256 = '90dabc138fc753aea8916d0774f71a4034c9fe1b1d3a027ac0283e09efcdd461'
EXPRESSION = '3.56+4.0312*V+85.06*V**2'
REQUIRED = ['SensorIdentity', 'StandardMapping', 'CalibrationCoordinate',
            'ExperimentalCoordinate', 'PhysicalGain', 'FitValidation']


def numeric_cells(data, value_offset, count):
    result = []
    for i in range(count):
        pos = value_offset + 10 * i
        if pos < 2 or pos + 8 > len(data):
            raise ValueError('Truncated or invalid RLT numerical block')
        kind = struct.unpack_from('<H', data, pos - 2)[0]
        if kind not in {0x1000, 0x5200, 0xd000}:
            raise ValueError(f'Unvalidated RLT cell type {kind:#x} at {pos-2}')
        value = struct.unpack_from('<d', data, pos)[0]
        if not np.isfinite(value): raise ValueError('Nonfinite RLT value')
        result.append(value)
    return np.array(result)


def plateau_stats(time, values, start, stop, units):
    if units not in {'mV', 'V'}:
        raise ValueError('Explicit voltage units required')
    if not np.isfinite([start, stop]).all() or start >= stop:
        raise ValueError('Invalid plateau interval')
    t, y = np.asarray(time), np.asarray(values)
    if t.shape != y.shape or t.ndim != 1 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0):
        raise ValueError('Invalid recorded time axis')
    if start < t[0] or stop > t[-1]: raise ValueError('Window outside recording')
    q = y[(t >= start) & (t <= stop)]
    if len(q) < 2 or not np.isfinite(q).all(): raise ValueError('Missing plateau samples')
    gain = .001 if units == 'mV' else 1.
    return dict(NRecordedSamples=len(q), Mean_V=float(q.mean()*gain),
                Median_V=float(np.median(q)*gain), SD_V=float(q.std(ddof=1)*gain),
                Min_V=float(q.min()*gain), Max_V=float(q.max()*gain))


def reconstruct_fit(raw_voltage, recorded_total):
    x, y = np.asarray(raw_voltage, float), np.asarray(recorded_total, float)
    if len(x) < 4 or x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError('Insufficient or invalid paired calibration observations')
    z = x-x[0]
    if np.linalg.matrix_rank(np.column_stack([np.ones(len(z)), z, z*z])) != 3:
        raise ValueError('Calibration predictor is not estimable')
    coef = np.polynomial.polynomial.polyfit(z, y, 2)
    predicted = np.polynomial.polynomial.polyval(z, coef)
    return dict(RecordedReference_V=float(x[0]), Coefficients=coef.tolist(),
                RMSE_RecordedConcentrationUnits=float(np.sqrt(np.mean((predicted-y)**2))),
                R2=float(1-np.sum((predicted-y)**2)/np.sum((y-y.mean())**2)))


def admission_decision(evidence):
    unresolved = [key for key in REQUIRED if evidence.get(key) is not True]
    return dict(Admitted=not unresolved, UnresolvedEvidence=unresolved,
                Status='SUPPORTED' if not unresolved else 'UNRESOLVED_PHYSICAL_CHAIN')


def recover_k1_rlt(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != RLT_SHA256:
        raise ValueError('RLT content differs from reviewed K1 file; offsets must not be reused')
    expected = {689: b'File Name', 1841: b'Time 1 (ms)', 1969: b'Time 2 (ms)',
                4145: b'Mean 1..2', 4401: b'Std. Dev. 1..2', 16473: b'Sheet 14',
                28823: b'23o03000_reduced_1.abf', 43159: b'K1 23/10/02'}
    for offset, text in expected.items():
        if data[offset:offset+len(text)] != text:
            raise ValueError(f'RLT schema evidence mismatch at {offset}')
    # Nine-row Statistics sheet; only eight rows enter the recorded XY vector.
    def column(index): return numeric_cells(data, 7555+index*9*10, 9)
    stats = pd.DataFrame(dict(RLTRow=np.arange(1,10), WindowStart_s=column(9)/1000,
        WindowEnd_s=column(10)/1000, RLTMean_mV=column(27), RLTSD_mV=column(29)))
    totals = numeric_cells(data, 18507, 8)
    voltages = numeric_cells(data, 18587, 8)
    np.testing.assert_allclose(voltages, stats.RLTMean_mV.iloc[:8]/1000, rtol=0, atol=1e-14)
    fitpoints = pd.DataFrame(dict(RLTRow=np.arange(1,9), RecordedFitConcentration=totals,
        RecordedInput_V=voltages, ConcentrationCellByteOffset=18507+np.arange(8)*10,
        VoltageCellByteOffset=18587+np.arange(8)*10,
        ChemicalStandardStatus='RLT_RECORDED_VALUES_SOLUTION_MAPPING_NOT_INDEPENDENTLY_CONFIRMED'))
    return stats, fitpoints


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args(); out = args.output
    out.mkdir(parents=True, exist_ok=False)
    rlt = FOLDER/'calibration/K1 231002.rlt'
    stats, fitpoints = recover_k1_rlt(rlt)
    stats.to_csv(out/'RLT_statistics_recovered.csv', index=False)
    fitpoints.to_csv(out/'RLT_fit_points_recovered.csv', index=False)
    fit = reconstruct_fit(fitpoints.RecordedInput_V, fitpoints.RecordedFitConcentration)
    (out/'reconstructed_fit.json').write_text(json.dumps(fit, indent=2))
    points = fitpoints.merge(stats, on='RLTRow', validate='one_to_one')
    points['RecordedReference_V'] = fit['RecordedReference_V']
    points['ReferenceSubtractedInput_V'] = points.RecordedInput_V-fit['RecordedReference_V']
    points['HistoricalEquationPrediction'] = evaluate_expression(EXPRESSION, points.ReferenceSubtractedInput_V.to_numpy())
    points['HistoricalResidual'] = points.HistoricalEquationPrediction-points.RecordedFitConcentration
    points['RLTImpliedIncrementAboveFirstPoint'] = points.RecordedFitConcentration-points.RecordedFitConcentration.iloc[0]
    points['ConcentrationUnitsClaim'] = 'HISTORICAL_RLT_mM_LABEL_NOT_ADMITTED_MEASUREMENT'
    details = []; headers = []; records = []; tags = []
    import pyabf
    for name in ['23o03000.abf', '23o03000_reduced_1.abf', '23o03000_reduced_1.bak']:
        path = FOLDER/'calibration'/name
        abf = pyabf.ABF(path)
        records.append(dict(Path=str(path), SHA256=hashlib.sha256(path.read_bytes()).hexdigest()))
        for when, label in zip(abf.tagTimesSec, abf.tagComments):
            tags.append(dict(File=name, Time_s=float(when), Label=label))
        for channel in abf.channelList:
            abf.setSweep(0, channel=channel)
            headers.append(dict(File=name, ChannelIndex=channel, ADC=abf._adcSection.nADCNum[channel],
                Label=abf.adcNames[channel], Units=abf.adcUnits[channel],
                DigitalToDeclaredUnitGain=abf._dataGain[channel], DigitalOffset=abf._dataOffset[channel],
                InstrumentScaleFactor=abf._adcSection.fInstrumentScaleFactor[channel],
                SignalGain=abf._adcSection.fSignalGain[channel],
                TelegraphEnabled=abf._adcSection.nTelegraphEnable[channel]))
            for row in stats.itertuples():
                result = plateau_stats(abf.sweepX, abf.sweepY, row.WindowStart_s, row.WindowEnd_s, abf.adcUnits[channel])
                details.append(dict(File=name, Channel=abf.adcNames[channel], RLTRow=row.RLTRow,
                    WindowStart_s=row.WindowStart_s, WindowEnd_s=row.WindowEnd_s, **result,
                    RLTMinusObservedMean_V=row.RLTMean_mV/1000-result['Mean_V']))
        if name == '23o03000.abf':
            original_time = abf.sweepX.copy(); original_data = abf.data.copy()
            original_tags = list(zip(abf.tagTimesSec, abf.tagComments))
    pd.DataFrame(details).to_csv(out/'plateau_window_channel_details.csv', index=False)
    pd.DataFrame(headers).to_csv(out/'voltage_channel_gain_metadata.csv', index=False)
    pd.DataFrame(tags).to_csv(out/'recorded_solution_tags.csv', index=False)
    for name, label in [('23o03000.abf','Original'), ('23o03000_reduced_1.abf','Reduced'), ('23o03000_reduced_1.bak','Backup')]:
        q = pd.DataFrame(details)
        q = q[q.File.eq(name) & q.Channel.eq('K_raw')].set_index('RLTRow')
        points[label+'KrawMean_mV'] = points.RLTRow.map(q.Mean_V)*1000
        points[label+'MinusRLT_mV'] = points[label+'KrawMean_mV']-points.RLTMean_mV
    points.to_csv(out/'plateau_table.csv', index=False)
    waves, _, history, errors = read_pxp_selected(FOLDER/'231003_Experiment.pxp')
    (out/'PXP_parse_warnings.json').write_text(json.dumps(errors, indent=2, default=str))
    (out/'PXP_history_inspected.txt').write_text(history)
    before_equation = history[:history.index('K_DH_10Hz10_1=')]
    zeroing = []
    for number, line in enumerate(before_equation.splitlines(), 1):
        m = re.search(r'root:([A-Za-z0-9_]+)\s*-=\s*([-+0-9.eE]+)', line)
        if m: zeroing.append(dict(HistoryLine=number, Wave=m[1], SubtractedValue_V=float(m[2])))
    pd.DataFrame(zeroing).to_csv(out/'experimental_zeroing_operations.csv', index=False)
    zero_sum = pd.DataFrame(zeroing).groupby('Wave').SubtractedValue_V.sum().to_dict()
    matched = []; dat_comparison = []; selected_waveforms = {}
    mapping = {6:('10Hz_10s',1), 12:('10Hz_10s',2), 8:('10Hz_30s',1), 14:('10Hz_30s',2),
               16:('5Hz_20s',1), 20:('5Hz_20s',2), 18:('2.5Hz_40s',1), 22:('2.5Hz_40s',2)}
    for region, filename in [('VH','slice1_VHC.dat'), ('DH','slice2_DHC.dat')]:
        with PatchMasterFile(FOLDER/filename) as patch:
            for series in patch[0]:
                count = int(series.hd['SeSeriesCount'])
                if count not in mapping: continue
                pid, repeat = mapping[count]
                voltage = waves[WaveKey('VoltagePXP',region,pid,repeat)]
                stored = waves[WaveKey('ExactHistoricalK',region,pid,repeat)]
                v = np.asarray(voltage.data, float); k = np.asarray(stored.data, float)
                predicted = evaluate_expression(EXPRESSION, v)
                if predicted.shape != k.shape: raise ValueError('Mismatched PXP waveform length')
                difference = predicted-k
                ident = dict(AnimalID=ANIMAL, Region=region, ProtocolID=pid, Repeat=repeat)
                matched.append(ident | dict(PXPVoltageWave=voltage.full_path, PXPStoredKWave=stored.full_path,
                    PXPVoltageUnits=voltage.data_units, HistoricalExpression=EXPRESSION,
                    NPoints=len(v), MaxHistoricalAbsoluteError=float(np.max(np.abs(difference))),
                    HistoricalRMSE=float(np.sqrt(np.mean(difference*difference))),
                    HistoricalProcessingReproduced=bool(np.allclose(predicted,k,rtol=3e-6,atol=3e-6)),
                    RecordedBackgroundSubtractionSum_V=zero_sum.get(voltage.name, np.nan),
                    CalibrationAdmission='UNRESOLVED_PHYSICAL_CHAIN', AbsoluteRestingKEstablished=False))
                # Adc-3 is the low-rate DAT candidate corresponding to the PXP
                # K-wave export. This diagnostic does not certify amplifier wiring.
                candidates = [t for t in series[0] if t.hd['TrAdcChannel'] == 3]
                if len(candidates) != 1: raise ValueError('DAT candidate identity ambiguous')
                trace = candidates[0]; raw = trace.values(); time = trace.times()
                if len(raw) != len(v) or trace.value_unit() != 'V' or not np.allclose(time,voltage.x_values()):
                    raise ValueError('DAT/PXP timing, length or voltage units conflict')
                subtraction = zero_sum.get(voltage.name)
                if subtraction is None: raise ValueError('Missing recorded PXP zero operation')
                for method, candidate in [('RECORDED_DAT_UNSMOOTHED',raw), ('EXISTING_BINOMIAL100_SENSITIVITY',binomial100(raw))]:
                    # Fixed unit gain and only the offset written in PXP history;
                    # neither gain nor offset is optimized against tissue amplitude.
                    error = candidate-subtraction-v
                    dat_comparison.append(ident | dict(DATFile=filename, SeriesCount=count,
                        ADC=trace.hd['TrAdcChannel'], ChannelLabel=trace.label(), Units=trace.value_unit(),
                        SamplingHz=1/trace.hd['TrXInterval'], DATScaler=trace.hd['TrDataScaler'],
                        DATZeroData=trace.hd['TrZeroData'], Method=method, AppliedAdditionalGain=1.,
                        RecordedBackgroundSubtractionSum_V=subtraction,
                        RMSE_V=float(np.sqrt(np.mean(error*error))), MaxAbsoluteError_V=float(np.max(np.abs(error))),
                        PhysicalWiringOrGainCertified=False))
                if pid == '10Hz_30s' and repeat == 1: selected_waveforms[region] = (voltage.x_values(),predicted,k)
    matched = pd.DataFrame(matched)
    if len(matched) != 16 or matched.duplicated(['Region','ProtocolID','Repeat']).any():
        raise ValueError('The matched chain must cover exactly 16 distinct primary traces')
    matched.to_csv(out/'matched_waveform_validation.csv', index=False)
    pd.DataFrame(dat_comparison).to_csv(out/'DAT_PXP_fixed_gain_processing_comparison.csv', index=False)
    evidence = dict(SensorIdentity=True, StandardMapping=None, CalibrationCoordinate=None,
                    ExperimentalCoordinate=None, PhysicalGain=None, FitValidation=None)
    decision = admission_decision(evidence)
    validation = [dict(Check='Sensor/session identity', Status='SUPPORTED_RECORDED_IDENTITY',
        Evidence='Notebook K1 made 02/10; ABF tag K1 made Oct 2; RLT K1 23/10/02'),
        dict(Check='Recorded standard scale', Status='NUMERICAL_RLT_LABELS_RECOVERED',
             Evidence='3.5 to 13.5; solution increments numerically implied, physical tag-to-window map unconfirmed'),
        dict(Check='ABF channel and unit metadata', Status='RECOVERED', Evidence='Kext ADC1, K_raw ADC5, K_ref ADC6; all mV'),
        dict(Check='Acquisition to fit input', Status='PROCESSING_UNRESOLVED',
             Evidence='RLT uses K_raw mean /1000; original/reduced/backup means differ; tag timing does not identify all RLT windows'),
        dict(Check='Historical polynomial reference', Status='RECONSTRUCTED_OPERATIONALLY_NOT_PHYSICALLY_CERTIFIED',
             Evidence=f"RLT input reference {fit['RecordedReference_V']:.12g} V reconstructs coefficients {fit['Coefficients']}"),
        dict(Check='Historical equation residual', Status='DESCRIBED_NOT_ACCEPTANCE_VALIDATED',
             Evidence=f"RMSE {np.sqrt(np.mean(points.HistoricalResidual**2)):.9g}; max abs {np.max(np.abs(points.HistoricalResidual)):.9g} recorded mM units"),
        dict(Check='Matched PXP historical waveforms', Status='REPRODUCED' if matched.HistoricalProcessingReproduced.all() else 'FAILED',
             Evidence=f"{int(matched.HistoricalProcessingReproduced.sum())}/16; no gain optimization"),
        dict(Check='Experimental physical reference/gain', Status='UNRESOLVED',
             Evidence='PXP subtracts trace-specific voltage backgrounds before polynomial; no independent mapping to calibration origin'),
        dict(Check='Absolute resting K', Status='NOT_ESTABLISHED',
             Evidence='Polynomial intercept and zeroed experimental baseline do not independently measure tissue resting concentration')]
    pd.DataFrame(validation).to_csv(out/'calibration_validation.csv', index=False)
    # An empty, explicit interface is preferable to unsupported concentration
    # numbers. Per-trial rejection decisions remain traceable in a separate file.
    pd.DataFrame(columns=['AnimalID','Region','ProtocolID','Repeat','Domain','Units',
        'DeltaKPeak_mM','RiseTime_25_75_s','DecayTime_75_25_s','AccumulationRate_mM_per_s',
        'ClearanceRate_mM_per_s','EF_AccumulationOverClearance','CalibrationValidationStatus',
        'AbsoluteRestingK_mM','AbsoluteRestingKEstablished']).to_csv(out/'calibrated_trial_features.csv',index=False)
    rejected = matched[['AnimalID','Region','ProtocolID','Repeat']].copy()
    rejected['Admitted'] = False; rejected['Reason'] = ';'.join(decision['UnresolvedEvidence'])
    rejected.to_csv(out/'trial_admission_decisions.csv',index=False)
    source_paths = [rlt,FOLDER/'231003_Experiment.pxp',FOLDER/'Notebook_03-Oct-2023.docx',
                    FOLDER/'slice1_VHC.dat',FOLDER/'slice2_DHC.dat']
    records += [dict(Path=str(path),SHA256=hashlib.sha256(path.read_bytes()).hexdigest()) for path in source_paths]
    pd.DataFrame(records).to_csv(out/'input_sha256.csv',index=False)
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for channel,label in enumerate(['Kext','K_raw','K_ref']):
        axes[0,0].plot(original_time,original_data[channel],lw=.7,label=label)
    axes[0,0].set(ylim=(-60,380),xlabel='Time (s)',ylabel='Recorded voltage (mV)',title='Original calibration; large switching artifacts clipped in view')
    axes[0,0].legend(fontsize=8)
    for row in stats.itertuples(): axes[0,0].axvspan(row.WindowStart_s,row.WindowEnd_s,color='gray',alpha=.12)
    z = points.ReferenceSubtractedInput_V.to_numpy(); axis = np.linspace(z.min(),z.max(),200)
    axes[0,1].scatter(z,points.RecordedFitConcentration,label='Recovered RLT points')
    axes[0,1].plot(axis,evaluate_expression(EXPRESSION,axis),label='Historical polynomial')
    axes[0,1].set(xlabel='RLT voltage minus first RLT reference (V)',ylabel='Recorded RLT concentration labels',title='Historical reconstruction; physical admission unresolved')
    axes[0,1].legend(fontsize=8)
    for ax,(region,(t,predicted,k)) in zip(axes[1],sorted(selected_waveforms.items())):
        ax.plot(t,k,label='Stored historical K',lw=2);ax.plot(t,predicted,'--',label='Exact expression',lw=1)
        ax.set(xlim=(0,180),xlabel='Trial time (s)',ylabel='Historical equation output; unvalidated mM',title=f'{region} 10Hz30 repeat 1: processing reproduction')
        ax.legend(fontsize=8)
    fig.savefig(out/'one_chain_evidence.png',dpi=160)
    summary = dict(AnimalID=ANIMAL, Sensor='K1 made 2023-10-02',**decision,
        RLTRecovery='BOUNDED_NUMERICAL_POINTS_AND_STATISTICS_RECOVERED_NOT_UNIVERSAL_DECODER',
        HistoricalMatchedTraces=int(matched.HistoricalProcessingReproduced.sum()),
        PrimaryTracesCompared=len(matched), AdmittedConcentrationTrials=0,
        AbsoluteRestingKEstablished=False, RemainingZT3Extension='NOT_STARTED_FIRST_CHAIN_UNRESOLVED',
        VoltageStatisticsRerun=False, CalibrationExpressionChanged=False,
        RLTReference_V=fit['RecordedReference_V'], ReconstructedCoefficients=fit['Coefficients'],
        HistoricalEquationRMSE_RecordedUnits=float(np.sqrt(np.mean(points.HistoricalResidual**2))))
    (out/'DECISION.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))


if __name__ == '__main__': main()
