"""Offline 3-D and 2-D linked viewer of saved ZT counterfactual outputs."""
from pathlib import Path
import json
import pandas as pd
from plotly.offline import get_plotlyjs
R=Path(__file__).resolve().parents[1]
d=pd.read_csv(R/'outputs/ZT_features.csv');d=d[d.series.eq('ZT')&d.load.gt(0)&d.prep_s.eq(20)]
cols=['mid','region','gk','mapping','formulation','ZT','load','baseline','absolute_peak','end','amplitude','t1e','tau','EF','phi','gkir','Pkgap','alpha1_over_alpha2','T50','gate_mean']
payload=d[cols].to_json(orient='records')
w=pd.read_csv(R/'outputs/ZT_waveform_medians.csv.gz')
html=r'''<!doctype html><html><head><meta charset="utf-8"><title>ZT-associated K-response explorer</title>
<style>body{font:15px system-ui,sans-serif;margin:24px;max-width:1600px}h1{font-size:25px;margin-bottom:8px}.controls{display:flex;gap:14px;flex-wrap:wrap;padding:12px;background:#f3f4f6}label{display:block;font-size:12px}select{display:block;font-size:14px;padding:6px;margin-top:4px}#plot{width:100%;height:700px}#profile{width:100%;height:400px}.note{line-height:1.5;max-width:1250px}.small{font-size:12px;color:#444}.status{font-weight:600;padding:8px}a{color:#145f84}table{border-collapse:collapse;margin-top:12px}td,th{padding:7px;border:1px solid #ddd}#detail{max-height:300px;overflow:auto}</style>
<script>__PLOTLY__</script></head><body><h1>Twenty-model potassium phenotypes: ZT3 → ZT8 → ZT15</h1>
<p class="note">These are <b>independently prepared static model states</b>, not a fitted circadian oscillator. Primary changes use within-region geometric-mean ratios from the author's deposited dye-coupling data. Dye counts are mapped to effective coupling as a declared hypothesis. Kir is unchanged in the primary mapping. Solid lines: DH-like; dashed: VH-like. Markers distinguish the three ZTs.</p>
<div class="controls">
<div><label>View<select id="view"><option value="kinetics">3-D K baseline / peak / log EF</option><option value="parameters">3-D Pgap / Kir / conversion ratio</option><option value="2d">2-D peak / log EF (WebGL fallback)</option></select></label></div>
<div><label>Parameter mapping<select id="mapping"><option value="dye_to_Pgap">Dye ratio → Pgap</option><option value="dye_to_Pgap_sqrt">Square-root ratio → Pgap</option><option value="dye_to_alphaS">Dye ratio → alpha_s only</option></select></label></div>
<div><label>Passive gK (native coefficient)<select id="gk"><option>5</option><option>0</option></select></label></div>
<div><label>Formulation<select id="form"><option value="cumulative">Cumulative</option><option value="generic7200">Generic:7200-s memory</option></select></label></div>
<div><label>Bath level (mM)<select id="load"><option>25</option><option>20</option><option>15</option><option>12.5</option><option>10</option><option>5</option></select></label></div>
<div><label>Show models<select id="models"><option value="all">All20</option><option value="DH">DH12</option><option value="VH">VH8</option><option value="four">D1,D2,D3,V1</option></select></label></div>
<div><label>Parameter-view marker value<select id="feature"><option value="phi">log EF</option><option value="baseline">Pre-input K</option><option value="absolute_peak">Peak K</option><option value="end">End-window K</option><option value="t1e">Direct t1/e</option><option value="tau">Fitted tau</option></select></label></div></div>
<div id="status" class="status"></div><div id="plot"></div><div id="profile"></div><div id="detail"></div>
<p class="note">Input is30 s with ε=0.1 s⁻¹ and a common4.8-mM reservoir baseline;20-s preparation and150-s post-input follow-up. “Baseline” is the mean of the last5 s before stimulation, not a verified equilibrium or a measured time-of-day potassium setpoint. The gK=5 variant is unrefitted and not newly membrane-validated. All Kir coefficients are strictly positive. Undefined EF/recovery remains missing.</p>
<p class="small">Colour/positions are model outputs. Twenty retained configurations are not twenty independent animals. No offline network access is needed. When WebGL is unavailable, select the2-D view. Numerical inputs: outputs/ZT_features.csv; mapping source: evidence/Coupling.csv. Protein→Kir sensitivity atZT15 and long-preparation comparisons are in the PDF/report tables, not folded into the primary3-D view.</p>
<script>
const data=__DATA__;const waves=__WAVES__;
const ids=[...Array(12)].map((_,i)=>'D'+(i+1)).concat([...Array(8)].map((_,i)=>'V'+(i+1)));
const $=s=>document.getElementById(s);let lastClick=null;
function n(x,k=4){return x===null||x===undefined?'missing':Number(x).toPrecision(k)}
function choose(){let map=$('mapping').value,form=$('form').value,gk=+$('gk').value,load=+$('load').value,mods=$('models').value;
return data.filter(r=>r.mapping===map&&r.formulation===form&&r.gk===gk&&r.load===load&&(mods==='all'||(mods==='four'?['D1','D2','D3','V1'].includes(r.mid):r.region===mods)));}
function showDetail(mid){let a=choose().filter(r=>r.mid===mid).sort((a,b)=>a.ZT-b.ZT);if(!a.length)return;lastClick=mid;let fields=['ZT','baseline','absolute_peak','end','t1e','tau','EF','gkir','Pkgap','alpha1_over_alpha2','T50'];$('detail').innerHTML='<h3>'+mid+' — exact saved values</h3><table><tr>'+fields.map(f=>'<th>'+f+'</th>').join('')+'</tr>'+a.map(r=>'<tr>'+fields.map(f=>'<td>'+n(r[f],6)+'</td>').join('')+'</tr>').join('')+'</table>';}
function draw(){let a=choose(),view=$('view').value,feat=$('feature').value,three=view!=='2d';if(!a.length){$('status').textContent='This sensitivity/formulation combination was not run. Generic7200 is available for the primary dye-to-Pgap mapping.';Plotly.purge('plot');return;}
let valid=a.filter(r=>r.phi!==null);$('status').textContent=a.length+' model-state records; '+valid.length+' have valid EF. Every line follows a fixed model across the three state hypotheses.';
let traces=[];if(view==='parameters'){
for(let mid of ids){let h=a.filter(r=>r.mid===mid).sort((a,b)=>a.ZT-b.ZT);if(!h.length)continue;traces.push({type:'scatter3d',mode:'lines',x:h.map(r=>Math.log10(r.Pkgap)),y:h.map(r=>Math.log10(r.gkir)),z:h.map(r=>Math.log10(r.alpha1_over_alpha2)),name:mid,line:{width:3,dash:mid.startsWith('D')?'solid':'dash'},showlegend:false,hoverinfo:'skip'});}
let c=a.filter(r=>r[feat]!==null);traces.push({type:'scatter3d',mode:'markers',x:c.map(r=>Math.log10(r.Pkgap)),y:c.map(r=>Math.log10(r.gkir)),z:c.map(r=>Math.log10(r.alpha1_over_alpha2)),marker:{size:5,color:c.map(r=>r[feat]),showscale:true,colorbar:{title:feat},symbol:c.map(r=>r.ZT===3?'circle':r.ZT===8?'diamond':'square')},customdata:c.map(r=>r.mid),text:c.map(r=>r.mid+' ZT'+r.ZT+'<br>'+feat+'='+n(r[feat])+'<br>Pgap='+n(r.Pkgap)+'<br>Kir='+n(r.gkir)),hovertemplate:'%{text}<extra></extra>',showlegend:false});
}else{
for(let mid of ids){let h=a.filter(r=>r.mid===mid).sort((a,b)=>a.ZT-b.ZT);if(!h.length)continue;let p={type:three?'scatter3d':'scatter',mode:'lines+markers',x:h.map(r=>three?r.baseline:r.absolute_peak),y:h.map(r=>three?r.absolute_peak:r.phi),name:mid,line:{width:three?4:2,dash:mid.startsWith('D')?'solid':'dash'},marker:{size:three?5:9,symbol:h.map(r=>r.ZT===3?'circle':r.ZT===8?'diamond':'square')},connectgaps:false,customdata:h.map(r=>r.mid),text:h.map(r=>r.mid+' ZT'+r.ZT+'<br>pre K='+n(r.baseline)+'mM<br>peak='+n(r.absolute_peak)+'mM<br>EF='+n(r.EF)+'<br>end='+n(r.end)+'mM'),hovertemplate:'%{text}<extra></extra>'};if(three)p.z=h.map(r=>r.phi);traces.push(p);}}
let scene=view==='parameters'?{xaxis:{title:'log10 effective Pgap'},yaxis:{title:'log10 Kir coefficient'},zaxis:{title:'log10 alpha1/alpha2'}}:{xaxis:{title:'Pre-input K(mM)'},yaxis:{title:'Peak K(mM)'},zaxis:{title:'log(EF)'}};
Plotly.react('plot',traces,{margin:{l:65,r:30,b:50,t:30},scene:{...scene,aspectmode:'cube'},legend:{font:{size:11}},xaxis:{title:'Peak K(mM)'},yaxis:{title:'log(EF)'},uirevision:'keep-camera'}, {responsive:true,displaylogo:false});$('plot').removeAllListeners?.('plotly_click');$('plot').on('plotly_click',e=>{let mid=e.points?.[0]?.customdata;if(mid)showDetail(mid)});
let traces2=[];for(let region of ['DH','VH'])for(let state of [3,8,15]){let w=waves.filter(r=>r.region===region&&r.ZT===state&&r.load===+$('load').value&&r.gk===+$('gk').value&&r.mapping===$('mapping').value&&r.formulation===$('form').value);if(w.length)traces2.push({type:'scatter',mode:'lines',x:w.map(r=>r.t_s),y:w.map(r=>r.Ko),name:region+' ZT'+state,line:{dash:region==='DH'?'solid':'dash'}})}
Plotly.react('profile',traces2,{title:{text:'Selected state/input mapping: pointwise regional median K trajectories'},xaxis:{title:'Time from input onset(s)'},yaxis:{title:'K(mM)'},margin:{l:65,r:30,b:55,t:65}}, {responsive:true,displaylogo:false});
if(lastClick)showDetail(lastClick);
}
for(let s of ['view','mapping','gk','form','load','models','feature'])$(s).addEventListener('change',draw);draw();
</script></body></html>'''
html=html.replace('__PLOTLY__',get_plotlyjs()).replace('__DATA__',payload).replace('__WAVES__',w.to_json(orient='records'))
(R/'ZT_Constellation_Explorer.html').write_text(html)
print('Wrote offline viewer;',len(d),'saved model-state-load records')
