"""Build an entirely offline linked 3-D/feature-strip explorer from saved tables.
No ODE calls; no surface interpolation; no CDN or remote resources.
"""
from pathlib import Path
import json
import pandas as pd
import numpy as np
from plotly.offline import get_plotlyjs
R=Path(__file__).resolve().parents[1]
c=pd.read_csv(R/'outputs/parameter_coordinates.csv')
d=pd.read_csv(R/'outputs/landscape_features.csv');d=d[d.kind.ne('no_load')]
fields=['record_id','display_id','kind','formulation','eps_per_s','bath_target_mM','input_product_mM_per_s','prescribed_excess_source_mM_per_s',
 'Ko_peak_mM','Ko_end_mM','Tau_decay_s','t1e_s','evoked_amplitude_mM','gate_max0_30','gate_end','tau_fit_R2','tau_status','t1e_status',
 'baseline_mM','Ko_end_minus_prestim_mM','sham_subtracted_end_mM','sham_drift0_180_mM','window_complete','fit_below_R2_0p9_flag']
payload={'models':json.loads(c.to_json(orient='records')),'rows':json.loads(d[fields].to_json(orient='records')),
         'identity':json.loads((R/'figures/identity_colours.json').read_text())}
template=r'''<!DOCTYPE html><html lang="en"><head><meta charset="UTF-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Astrocyte K: parameter constellations and load responses</title>
<style>
body{font:14px/1.4 system-ui,sans-serif;color:#18212a;background:#f5f7fa;margin:0}header{padding:22px 30px;background:#142b3a;color:white}header h1{margin:0 0 7px;font-size:25px}header p{margin:0;max-width:1120px}.controls{display:flex;flex-wrap:wrap;gap:16px;padding:14px 24px;background:white;border-bottom:1px solid #ccd3da}.controls label{display:flex;flex-direction:column;font-size:12px;font-weight:650;gap:4px}select{max-width:310px;padding:6px;border:1px solid #b5c0cc;border-radius:4px;background:white}main{padding:15px 24px}.notice{padding:10px 13px;border:1px solid #b8c5d1;background:#edf3f7;margin-bottom:12px}.grid{display:grid;grid-template-columns:minmax(580px,1.4fr) minmax(420px,1fr);gap:15px}.box{background:white;border:1px solid #dde2e7;border-radius:6px;overflow:hidden}.box h2{font-size:16px;margin:12px 16px 0}.caption{font-size:12px;margin:8px 16px;color:#475569}.chart{height:670px}.strips{max-height:600px;overflow:auto;padding:8px 10px}table{border-collapse:separate;border-spacing:3px;width:100%;font-variant-numeric:tabular-nums}th{font-size:11px;position:sticky;top:0;background:white;z-index:1;padding:4px}td{font-size:12px;padding:7px 4px;text-align:center}td.name{text-align:left;background:white;cursor:pointer;white-space:nowrap}.swatch{display:inline-block;width:12px;height:12px;border:1px solid #46515f;margin-right:5px;vertical-align:middle}.selected td.name{font-weight:800;text-decoration:underline}.grey{color:#475569;background:repeating-linear-gradient(45deg,#e3e5e7,#e3e5e7 5px,#f1f2f3 5px,#f1f2f3 10px)}.key{margin:10px 16px;height:12px;background:linear-gradient(to right,#440154,#3b528b,#21918c,#5ec962,#fde725)}.limits{display:flex;justify-content:space-between;margin:0 16px;font-size:12px}.detail{padding:10px 15px;font-size:12px;background:#f0f5f8;word-break:break-word}.linechart{height:350px}.foot{font-size:12px;margin:14px 0;max-width:1200px}.tag{display:inline-block;border-radius:3px;background:#e9eef3;padding:1px 4px;font-size:10px}.strong{font-weight:750}input[type=range]{width:180px}@media(max-width:1050px){.grid{grid-template-columns:1fr}.chart{height:580px}.strips{max-height:720px}}
</style><script>__PLOTLY__</script></head><body>
<header><h1>Fixed parameter constellations, changing potassium responses</h1><p>Signed gate midpoint T50, Kir coefficient and α1/α2 = gt/gs locate each unchanged model. Coloured squares encode the five loading levels. This is a projection of the sampled models, not an interpolated parameter surface.</p></header>
<div class="controls">
<label>Model collection<select id="subset"><option value="four">Four joint-pharmacology examples</option><option value="all">All 20 CONTROL-qualified models</option></select></label>
<label>Kinetic quantity<select id="feature"><option value="Ko_peak_mM">Absolute peak potassium (mM)</option><option value="Ko_end_mM">Potassium at 180 s (mM)</option><option value="Tau_decay_s">Post-stimulus log-fit tau (s)</option><option value="t1e_s">Direct t1/e recovery (s)</option><option value="evoked_amplitude_mM">Evoked amplitude above baseline (mM)</option><option value="gate_max0_30">Maximum gate during first 30 s</option><option value="tau_fit_R2">Log-decay-fit R²</option><option value="sham_subtracted_end_mM">Endpoint minus no-load endpoint (mM)</option></select></label>
<label>Input protocol<select id="kind"><option value="pulse">30-s input, then 150-s observation</option><option value="sustained">Source maintained for all 180 s</option></select></label>
<label>Exchange ε (s⁻¹)<select id="eps"><option value="0.003">0.003</option><option value="0.03">0.03</option><option value="0.1" selected>0.1</option><option value="1">1</option></select></label>
<label>Model version<select id="form"><option value="cumulative">Original cumulative (λ=0)</option><option value="generic_7200s">Generic (memory=7,200 s)</option></select></label>
<label>3-D point colour<select id="colour"><option value="identity">Configuration identity</option><option value="feature">Kinetic value at selected load</option></select></label>
<label>Row order<select id="order"><option value="parameter_row_order">Fixed parameter-similarity order</option><option value="response_row_order">Reference kinetic-response order</option></select></label>
<label>View azimuth<input id="yaw" type="range" min="-180" max="180" value="-62"></label><label>View elevation<input id="pitch" type="range" min="5" max="80" value="23"></label><label>Selected bath level: <span id="loadlabel"></span><input id="load" type="range" min="0" max="4" step="1" value="4"></label>
</div>
<main><div id="notice" class="notice"></div><div class="grid"><section class="box"><h2>Rotate the constellation map; click a model for its full parameter record</h2><div id="space" class="chart"></div><div id="detail" class="detail">Click a model or its name. D1, D2, D3 and V1 retain the identities used in the preceding report.</div></section>
<section class="box"><h2 id="tabletitle"></h2><p class="caption">Point/name colour identifies the model; square colour identifies the feature value. Each row lists the five tested B levels. * marks the selected four; † flags log-fit R² below 0.90 without deleting the value.</p><div class="key"></div><div id="limits" class="limits"></div><div id="strips" class="strips"></div><p class="caption">Grey × is missing/unsupported, never a zero. Hover over any square for the actual run and QC status. P groups summarize parameter geometry; F groups summarize the separate reference response vector.</p></section></div>
<section class="box" style="margin-top:15px"><h2>How the selected feature changes with input for the fixed models</h2><div id="curves" class="linechart"></div></section>
<p class="foot"><span class="strong">Scope:</span> all models retain their original intrinsic parameters and region labels. Sources use a shared initial state, a 20-s preparation and fixed observation windows, not individually equilibrated baselines. Colours are held on a common scale across all twenty sources and both versions for each displayed input family. Changing ε also changes extracellular exchange; εB is not the net flux ε(B−Ko). No animal inference, healthy-reference fitting, or independent parameter perturbation is performed here.</p>
<p class="foot"><span class="strong">Feature definitions:</span> “tau” is the explicitly declared log-linear decay fit over the 75–25% excess-K interval. It is a secondary fitted descriptor, not the direct time to A/e. Tau is unavailable when the necessary post-stimulus interval is missing, occurs during stimulation, or the source never ends. The 180-s concentration is a finite-time endpoint, not an asserted equilibrium. Numerical values and provenance are in the CSV files accompanying this offline viewer.</p>
</main><script>
const DATA=__DATA__; const cv=document.createElement('canvas'); const HAS_GL=!!(cv.getContext('webgl2')||cv.getContext('webgl'));  const B=[5,10,15,20,25]; const $=id=>document.getElementById(id); let selected='D1';
const fNames={Ko_peak_mM:['Absolute peak potassium','mM'],Ko_end_mM:['Potassium at 180 s','mM'],Tau_decay_s:['Post-stimulus log-fit tau','s'],t1e_s:['Direct t1/e','s'],evoked_amplitude_mM:['Evoked amplitude','mM'],gate_max0_30:['Recruitment in the first 30 s','fraction'],tau_fit_R2:['Log-fit R²',''],sham_subtracted_end_mM:['Endpoint minus no-load endpoint','mM']};
const stops=[[68,1,84],[59,82,139],[33,145,140],[94,201,98],[253,231,37]];
function fmt(x,n=3){return x===null||!Number.isFinite(x)?'×':Number(x).toPrecision(n).replace(/\.0+(?=$|e)/,'');}
function palette(u){u=Math.min(1,Math.max(0,u));let q=u*4,i=Math.min(3,Math.floor(q)),t=q-i;return stops[i].map((v,j)=>Math.round(v+(stops[i+1][j]-v)*t));}
function row(mid,b,rows){return rows.find(r=>r.display_id===mid&&r.bath_target_mM===b);}
function redraw(){
 const kind=$('kind').value;let ep=+$('eps').value;
 Array.from($('eps').options).forEach(o=>o.disabled=kind==='sustained'&&![.003,1].includes(+o.value));
 if(kind==='sustained'&&![.003,1].includes(ep)){ep=1;$('eps').value='1';}
 const form=$('form').value,feature=$('feature').value,subset=$('subset').value,order=$('order').value,load=B[+$('load').value];
 let models=DATA.models.filter(m=>subset==='all'||m.selected_four).sort((a,b)=>a[order]-b[order]);
 let rows=DATA.rows.filter(r=>r.kind===kind&&r.eps_per_s===ep&&r.formulation===form);
 let values=DATA.rows.filter(r=>r.kind===kind&&r.eps_per_s===ep).map(r=>r[feature]).filter(v=>v!==null&&Number.isFinite(v));
 let lo=values.length?Math.min(...values):0,hi=values.length?Math.max(...values):1;let log=['Tau_decay_s','t1e_s'].includes(feature)&&lo>0;if(hi===lo)hi=lo+1e-3;
 const scale=v=>log?(Math.log(v)-Math.log(lo))/(Math.log(hi)-Math.log(lo)):(v-lo)/(hi-lo);
 const cellcolour=v=>v===null?'#ddd':'rgb('+palette(scale(v)).join(',')+')';
 $('loadlabel').textContent=`B=${load} mM; εB=${fmt(ep*load)} mM/s`;
 $('limits').innerHTML=values.length?`<span>${fmt(lo)} ${fNames[feature][1]}</span><span>${log?'log colour scale':'linear colour scale'}</span><span>${fmt(hi)} ${fNames[feature][1]}</span>`:'<span>No defined values for this metric/protocol.</span>';
 document.querySelector('.key').style.background=values.length?'linear-gradient(to right,#440154,#3b528b,#21918c,#5ec962,#fde725)':'#ddd';
 $('notice').innerHTML=`<b>${models.length} fixed models</b> · ${kind==='pulse'?'30-s rectangular source':'180-s uninterrupted reservoir'} · ε=${ep} s⁻¹ · ${form==='cumulative'?'original cumulative equations':'generic memory 7,200 s'}. `+(kind==='sustained'&&['Tau_decay_s','t1e_s'].includes(feature)?'<b>There is no stimulus offset: a post-stimulus recovery value is not assigned.</b>':'Use the direct t1/e view alongside tau: a single exponential need not describe the full falling phase.');
 const pointFeature=$('colour').value==='feature';
 const pointvalues=models.map(m=>row(m.display_id,load,rows)?.[feature]??null);
 let hover=models.map((m,i)=>`${m.display_id} (${m.phenotype}-like${m.selected_four?', selected example':''})<br>T50=${fmt(m.gate_midpoint_mM)} mM<br>gKir=${fmt(m.gKir_native)} native<br>α1/α2=${fmt(m.alpha1_over_alpha2)}<br>${fNames[feature][0]}=${fmt(pointvalues[i],5)} ${fNames[feature][1]}<extra></extra>`);
 let tr={name:'models',type:'scatter3d',mode:'markers+text',x:models.map(m=>m.gate_midpoint_mM),y:models.map(m=>m.log10_gKir),z:models.map(m=>m.log10_alpha1_over_alpha2),
 text:models.map(m=>m.display_id+(m.selected_four?'*':'')),textposition:'top center',textfont:{size:11,color:'#17212a'},customdata:models.map(m=>m.display_id),hovertemplate:hover,
 marker:{size:models.map(m=>m.display_id===selected?10:m.selected_four?8:5),symbol:models.map(m=>m.phenotype==='DH'?'circle':'diamond'),color:models.map((m,i)=>pointFeature?cellcolour(pointvalues[i]):DATA.identity[m.display_id]),opacity:1,line:{color:'#26313c',width:1}}};
 const layout={margin:{l:0,r:15,t:10,b:0},uirevision:'keep-camera',scene:{uirevision:'keep-camera',xaxis:{title:'Gate midpoint T50 (mM)',range:[-52,146]},yaxis:{title:'Kir coefficient (log)',range:[Math.log10(15),3],tickvals:[20,50,100,300,1000].map(Math.log10),ticktext:['20','50','100','300','1000']},zaxis:{title:'α1/α2 = gt/gs (log)',range:[Math.log10(.006),Math.log10(20)],tickvals:[.01,.03,.1,.3,1,3,10].map(Math.log10),ticktext:['.01','.03','.1','.3','1','3','10']},aspectmode:'cube'},showlegend:false};
 const yaw=+$('yaw').value*Math.PI/180,pitch=+$('pitch').value*Math.PI/180;
 if(HAS_GL){layout.scene.camera={eye:{x:1.8*Math.cos(yaw)*Math.cos(pitch),y:1.8*Math.sin(yaw)*Math.cos(pitch),z:1.8*Math.sin(pitch)}};Plotly.react('space',[tr],layout,{responsive:true,displaylogo:false});}
 else {
  const normXYZ=(x,y,z)=>[(x+52)/198*2-1,(y-Math.log10(15))/(3-Math.log10(15))*2-1,(z-Math.log10(.006))/(Math.log10(20)-Math.log10(.006))*2-1];
  const project=([x,y,z])=>[Math.cos(yaw)*x-Math.sin(yaw)*y,Math.sin(pitch)*(Math.sin(yaw)*x+Math.cos(yaw)*y)+Math.cos(pitch)*z];
  const lines=[];
  for(let dim=0;dim<3;dim++)for(const a of [-1,1])for(const b of [-1,1]){let A=[0,0,0],B=[0,0,0],rest=[0,1,2].filter(x=>x!==dim);A[dim]=-1;B[dim]=1;A[rest[0]]=B[rest[0]]=a;A[rest[1]]=B[rest[1]]=b;let p=project(A),q=project(B);lines.push({type:'scatter',mode:'lines',x:[p[0],q[0]],y:[p[1],q[1]],line:{color:'#c8d1da',width:1},hoverinfo:'skip',showlegend:false});}
  const points=models.map(m=>project(normXYZ(m.gate_midpoint_mM,m.log10_gKir,m.log10_alpha1_over_alpha2)));
  const tx={...tr,type:'scatter',x:points.map(p=>p[0]),y:points.map(p=>p[1])};delete tx.z;tx.marker.size=models.map(m=>m.display_id===selected?20:m.selected_four?16:11);
  const anns=[];const tick=(xyz,label)=>{const p=project(xyz);anns.push({x:p[0],y:p[1],text:label,showarrow:false,font:{size:10,color:'#334455'},yshift:-14})};
  for(const v of [-50,0,50,100,150])tick(normXYZ(v,Math.log10(15),Math.log10(.006)),String(v));
  for(const v of [20,100,1000])tick(normXYZ(-52,Math.log10(v),Math.log10(.006)),String(v));
  for(const v of [.01,.1,1,10])tick(normXYZ(-52,Math.log10(15),Math.log10(v)),String(v));
  for(const [xyz,label] of [[[1.2,-1,-1],'T50 (mM)'],[[-1,1.25,-1],'gKir (log)'],[[-1,-1,1.22],'α1/α2 (log)']]){const p=project(xyz);anns.push({x:p[0],y:p[1],text:label,showarrow:false,font:{size:12,color:'#172b3a'},yshift:-16});}
  Plotly.react('space',[...lines,tx],{margin:{l:20,r:20,t:50,b:20},xaxis:{visible:false,range:[-2.2,2.2]},yaxis:{visible:false,range:[-2,2.1],scaleanchor:'x'},annotations:anns,showlegend:false,title:{text:'3-D projection · rotate with the view sliders (SVG fallback)',font:{size:12}},uirevision:'svg-camera'},{responsive:true,displaylogo:false});
 }
 $('tabletitle').textContent=fNames[feature][0]+' across the five input levels';
 let html='<table><thead><tr><th>Model</th>'+B.map(b=>`<th>B ${b}<br>εB ${fmt(ep*b)}</th>`).join('')+'</tr></thead><tbody>';
 for(const m of models){html+=`<tr class="${m.display_id===selected?'selected':''}"><td class="name" data-mid="${m.display_id}" title="${m.sid}"><span class="swatch" style="background:${DATA.identity[m.display_id]}"></span>${m.display_id}${m.selected_four?'*':''} <span class="tag">P${m.parameter_cluster}/F${m.response_cluster}</span></td>`;
 for(const b of B){const r=row(m.display_id,b,rows),v=r?.[feature]??null;let good=v!==null;
 let tip=`${r?.record_id}\n${fNames[feature][0]}=${fmt(v,7)} ${fNames[feature][1]}\nPre-stimulation K0=${fmt(r?.baseline_mM,6)} mM\nTau status: ${r?.tau_status}\nFit R2=${fmt(r?.tau_fit_R2,6)}\nDirect t1/e status: ${r?.t1e_status}\nNo-load drift=${fmt(r?.sham_drift0_180_mM,6)} mM`;
 html+=`<td class="${good?'':'grey'}" style="${good?'background:'+cellcolour(v)+';color:'+(scale(v)<.50?'white':'#121820'):''}" title="${tip}">${fmt(v,4)}${feature==='Tau_decay_s'&&r?.fit_below_R2_0p9_flag?'†':''}</td>`;}
 html+='</tr>';}
 $('strips').innerHTML=html+'</tbody></table>';
 document.querySelectorAll('[data-mid]').forEach(el=>el.onclick=()=>{selected=el.dataset.mid;redraw();});
 let curves=models.map(m=>{let rs=B.map(b=>row(m.display_id,b,rows));return {type:'scatter',mode:'lines+markers',name:m.display_id+(m.selected_four?'*':''),x:B.map(b=>ep*b),y:rs.map(r=>r?.[feature]??null),connectgaps:false,line:{color:DATA.identity[m.display_id],width:m.display_id===selected?4:m.selected_four?2:1},marker:{size:m.display_id===selected?8:5},opacity:m.display_id===selected?1:.8,hovertemplate:`${m.display_id}<br>εB=%{x}<br>value=%{y}<extra></extra>`}});
 Plotly.react('curves',curves,{margin:{l:75,r:25,t:20,b:55},xaxis:{title:'εB (mM/s); points are the tested bath levels'},yaxis:{title:fNames[feature][0]+' ('+fNames[feature][1]+')'},legend:{orientation:'h',y:-.25,font:{size:10}},uirevision:'curves'},{responsive:true,displaylogo:false});
 const m=DATA.models.find(m=>m.display_id===selected);const rr=row(selected,load,rows);
 if(m)$('detail').innerHTML=`<b>${m.display_id}: ${m.sid}</b><br>Intrinsic hash: ${m.intrinsic_parameter_hash}<br>α1=${fmt(m.alpha1,6)}; α2=${fmt(m.alpha2,6)}; ratio=${fmt(m.alpha1_over_alpha2,6)}. Active Pgap=pk×d=${fmt(m.Pkgap_runtime,6)}; gate slope=${fmt(m.gate_slope_native,6)}; wa/wo=${fmt(m.wa/m.wo,6)}.<br>Selected run: ${rr?.record_id??'outside current selection'}. Other intrinsic parameters also vary: this projection does not isolate causal effects of its three axes.`;
}
for(const id of ['subset','feature','kind','eps','form','colour','order','load','yaw','pitch'])$(id).addEventListener('change',redraw);
redraw();$('space').on('plotly_click',e=>{if(e.points[0].customdata){selected=e.points[0].customdata;redraw();}});
</script></body></html>'''
html=template.replace('__DATA__',json.dumps(payload,separators=(',',':'),allow_nan=False)).replace('__PLOTLY__',get_plotlyjs())
(R/'K_Constellation_Explorer.html').write_text(html,encoding='utf-8')
print('Offline explorer written:',len(html.encode()),'bytes; no external dependencies.')
