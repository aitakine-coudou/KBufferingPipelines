#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
import json, numpy as np, pandas as pd
ROOT=Path(__file__).resolve().parents[1];TAB=ROOT/'tables'

def esc(s):return str(s).replace('_','\\_').replace('&','\\&')

def write_table(path,cols,headers,rows,align=None):
 align=align or ('l'+'r'*(len(cols)-1));lines=['\\begin{tabular}{'+align+'}','\\toprule',' & '.join(headers)+r' \\','\\midrule']
 for _,r in rows.iterrows():
  vals=[]
  for c in cols:
   v=r[c]
   if isinstance(v,(float,np.floating)):
    vals.append(f'{v:.4g}')
   else:vals.append(esc(v))
  lines.append(' & '.join(vals)+r' \\')
 lines+=['\\bottomrule','\\end{tabular}'];Path(path).write_text('\n'.join(lines))

sel=pd.read_csv(TAB/'selected_configurations.csv')
write_table(TAB/'selected_configurations_table.tex',['representative_label','experiment','current_na','gki','pk','d','zth','zs'],['Representative','Condition','nA','$g_{Kir}$','$P_K$','$d_{gap}$','$Z_t$','$Z_s$'],sel)
fam=pd.read_csv(TAB/'original_equilibrium_families_jacobian.csv')
write_table(TAB/'families_table.tex',['label','family','V','Kbath','X','transverse_max_real'],['Representative','Family','$V_a^*$','$K_b^*$','$X^*$','max Re $\\lambda_\\perp$'],fam)
sc=pd.read_csv(TAB/'piecewise_scenario_metrics.csv')
write_table(TAB/'piecewise_scenarios_table.tex',['scenario','peak_V','peak_Ko','local_integral','spatial_integral','gate_max'],['Scenario','$V_{peak}$','$K_{o,peak}$','$\\int|J_t|$','$\\int|J_s|$','$\\chi_{max}$'],sc)
pc=pd.read_csv(TAB/'poincare_floquet_multipliers.csv')
write_table(TAB/'poincare_table.tex',['tau_s','spectral_radius','fixed_residual','iterations'],['$\\tau_s$ (s)','$\\rho(DP)$','return residual','iterations'],pc)
# summary
rec=pd.read_csv(TAB/'piecewise_recovery_validation.csv');q=pd.read_csv(TAB/'structural_neutral_direction_pulse_sensitivity.csv');pairs=pd.read_csv(TAB/'biological_parameter_degeneracy_pairwise.csv');ness=pd.read_csv(TAB/'sustained_ness_all_roots.csv');ref=json.loads((TAB/'refinement_summary.json').read_text());floq=pd.read_csv(TAB/'poincare_floquet_multipliers.csv')
summary={
'n_selected':int(len(sel)),
'coord_error_max':float(rec.coord_transform_max_error.max()),
'V_rmse_tau7200_max':float(rec.V_rmse_tau7200.max()),
'Ko_rmse_tau7200_max':float(rec.Ko_rmse_tau7200.max()),
'neutral_Vpeak_range':float(q.V_peak.max()-q.V_peak.min()),
'neutral_Js_range':float(q.spatial_integral.max()-q.spatial_integral.min()),
'parameter_pair_V_rmse_min':float(pairs.V_RMSE.min()),
'parameter_pair_V_rmse_max':float(pairs.V_RMSE.max()),
'parameter_pair_Ko_rmse_max':float(pairs.Ko_RMSE.max()),
'ness_rows':int(len(ness)),
'ness_max_residual':float(ness.residual.max()),
'jax_fd_max_relative_error':float(ref['max_jax_fd_relative_error']),
'poincare_spectral_radius':float(floq.spectral_radius.iloc[0]),
'poincare_fixed_residual':float(floq.fixed_residual.iloc[0]),
}
(TAB/'report_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
