"""Conditional replay of the two final preserved 450-point PopSpike states.

This is an inspection of historical dose-variant working arrays, not admission
of those variants or a general implementation of missing PopSpike detection.
Active boundary counts are inferred from the preserved PSP bridge segments.
No window or gain is fitted to an Excel value or biological response target.
"""
from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.signal import convolve
from scipy.special import comb

OUT = Path(__file__).resolve().parent
ACTIVE_COUNTS = {"231002": 12, "231003": 14}


def conditional_replay(copy, starts, ends, count):
    kernel = comb(20, np.arange(21)) / 2**20
    smooth = convolve(np.pad(np.asarray(copy, dtype=float), (10, 10), mode="reflect"), kernel, mode="valid")
    reflected, psp = smooth.copy(), smooth.copy()
    previous = -1
    used = []
    for a, b in zip(starts[1:], ends[1:]):
        a, b = float(a), float(b)
        if a < previous: a = previous + 1
        if not 0 <= a < b < len(smooth): continue
        if len(used) == count: break
        points = np.arange(int(np.ceil(a)), int(b) + 1)
        line = smooth[int(a)] + (smooth[int(b)] - smooth[int(a)]) * (points-a) / (b-a)
        reflected[points] = 2*line - smooth[points]
        psp[points] = line
        used.append({"StartIndex": a, "EndIndex": b, "PointsModified": len(points)})
        previous = b
    sign = np.where(reflected < 0, -1, 1)
    return smooth, reflected*sign, psp*sign, used


def main():
    checks, bounds = [], []
    for date in ["231002", "231003"]:
        with np.load(OUT/f"{date}_small_original_waves.npz", allow_pickle=False) as z:
            copy, inter, psp, generic, starts, ends = [z["root:LFP:"+n].astype(float) for n in
                ["copy", "intermidiate", "PSPwave", "integral wave", "PS2 start", "PS2 end"]]
            smooth, reconstructed, reconstructed_psp, used = conditional_replay(copy, starts, ends, ACTIVE_COUNTS[date])
            actual_last_call = "VH_10Hz30_60A_lfp" if date == "231002" else "DH_10Hz30_320A_lfp"
            full_name = next(k for k in z.files if k.endswith(actual_last_call+" integral"))
            psp_name = next(k for k in z.files if k.endswith(actual_last_call+"_PSP integral"))
            assert np.array_equal(generic, z[full_name])
            for k, u in enumerate(used, 1): bounds.append({"DateCode":date,"BoundaryOrdinal":k,**u})
            index = np.arange(len(copy)); dt = 0.0001
            pd.DataFrame({"Point":index,"Time_s":index*dt,"StoredCopy_V":copy,
                          "Binomial10Candidate_V":smooth,"StoredFullTransformed_V":inter,
                          "ConditionalFullReplay_V":reconstructed,"FullError_V":reconstructed-inter,
                          "StoredPSPBridge_V":psp,"ConditionalPSPReplay_V":reconstructed_psp,
                          "PSPError_V":reconstructed_psp-psp}).to_csv(OUT/f"{date}_450point_replay.csv",index=False)
            first_end=int(ends[1])
            checks.append({"DateCode":date,"FinalWorkingCall":actual_last_call,
                "StandardBiologicalTrial":False,"Samples":len(copy),"InputDt_s":dt,
                "ActiveBoundaryCountInferredFromPreservedPSP":ACTIVE_COUNTS[date],
                "FullMaxAbsoluteError_V":float(np.max(np.abs(reconstructed-inter))),
                "FullRMSE_V":float(np.sqrt(np.mean((reconstructed-inter)**2))),
                "PSPMaxAbsoluteError_V":float(np.max(np.abs(reconstructed_psp-psp))),
                "FullMaxErrorAfterFirstBridge_V":float(np.max(np.abs(reconstructed[first_end+1:]-inter[first_end+1:]))),
                "ExactFloat32FullEquality":bool(np.array_equal(reconstructed.astype(np.float32),inter.astype(np.float32))),
                "StrictNumericalFullPass":bool(np.all(np.isclose(reconstructed,inter,rtol=1e-10,atol=1e-12))),
                "StoredFullArea_Vs":float(np.trapezoid(inter,dx=dt)),"StoredFullIntegralLast":float(z[full_name][-1]),
                "StoredFullAreaError_Vs":float(np.trapezoid(inter,dx=dt)-z[full_name][-1]),
                "StoredPSPArea_Vs":float(np.trapezoid(psp,dx=dt)),"StoredPSPIntegralLast":float(z[psp_name][-1]),
                "StoredPSPAreaError_Vs":float(np.trapezoid(psp,dx=dt)-z[psp_name][-1]),
                "GeneralPSDetectorRecovered":False,"NoExcelWindowOrGainFit":True,
                "Interpretation":"Conditional replay only; first-bridge precision and active-boundary detection remain unresolved."})
    pd.DataFrame(checks).to_csv(OUT/"preserved_working_state_replay_checks.csv",index=False)
    pd.DataFrame(bounds).to_csv(OUT/"preserved_working_state_active_bounds.csv",index=False)
    (OUT/"preserved_working_state_replay_checks.json").write_text(json.dumps(checks,indent=2)+"\n")
    print(json.dumps(checks,indent=2))


if __name__=="__main__": main()
