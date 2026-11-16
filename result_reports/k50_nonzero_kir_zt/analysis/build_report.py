"""Build report and vector figure books from completed outputs. No numerical runs."""
from pathlib import Path
import json,html,re
import numpy as np,pandas as pd,fitz
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,PageBreak,Table,TableStyle,Image,KeepTogether
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
R=Path(__file__).resolve().parents[1];O=R/'outputs';F=R/'figures';REP=R/'report';REP.mkdir(exist_ok=True)
from matplotlib.font_manager import findfont,FontProperties
for nm,family,weight in [('DS','DejaVu Sans','normal'),('DSB','DejaVu Sans','bold'),('DSerif','DejaVu Serif','normal'),('DSerifB','DejaVu Serif','bold')]:
 pdfmetrics.registerFont(TTFont(nm,findfont(FontProperties(family=family,weight=weight))))
pdfmetrics.registerFontFamily('DS',normal='DS',bold='DSB',italic='DS',boldItalic='DSB');pdfmetrics.registerFontFamily('DSerif',normal='DSerif',bold='DSerifB',italic='DSerif',boldItalic='DSerifB')
styles=getSampleStyleSheet();styles.add(ParagraphStyle(name='BodyNew',fontName='DSerif',fontSize=10,leading=14,spaceAfter=8));styles.add(ParagraphStyle(name='HeadingNew',fontName='DSB',fontSize=16,leading=20,spaceAfter=13));styles.add(ParagraphStyle(name='SubNew',fontName='DSB',fontSize=11,leading=15,spaceAfter=7));styles.add(ParagraphStyle(name='SmallNew',fontName='DS',fontSize=8.5,leading=11,spaceAfter=7));styles.add(ParagraphStyle(name='TitleNew',fontName='DSB',fontSize=23,leading=28,spaceAfter=18));styles.add(ParagraphStyle(name='TableNew',fontName='DS',fontSize=8.1,leading=11));styles.add(ParagraphStyle(name='CaptionNew',fontName='DS',fontSize=8.4,leading=11,spaceAfter=10))
M={m['id']:m for m in json.loads((F/'figure_manifest.json').read_text())};story=[];md=[]
def para(t,style='BodyNew'):
 story.append(Paragraph(t,styles[style]));md.append(re.sub('<[^>]+>','',t)+'\n')
def head(t):para(t,'HeadingNew');md[-1]='# '+md[-1]
def sub(t):para(t,'SubNew');md[-1]='## '+md[-1]
def page(t):
 if story:story.append(PageBreak())
 head(t)
def table(rows,widths=None):
 ts=[[Paragraph(str(x),styles['TableNew']) for x in row] for row in rows];t=Table(ts,colWidths=widths,repeatRows=1,hAlign='LEFT');t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#eaf0f4')),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),.6,colors.HexColor('#51616b')),('LINEBELOW',(0,-1),(-1,-1),.4,colors.HexColor('#b8c2c8')),('LEFTPADDING',(0,0),(-1,-1),5),('RIGHTPADDING',(0,0),(-1,-1),5),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)]));story.append(t);story.append(Spacer(1,10));md.extend([' | '.join(map(str,row))+'\n' for row in rows])
def plot(code,height=300,caption=True):
 from PIL import Image as PI
 p=F/(code+'.png');w,h=PI.open(p).size;scale=min(505/w,height/h);story.append(Image(str(p),w*scale,h*scale,hAlign='CENTER'))
 if caption:para('<b>'+code+'. '+html.escape(M[code]['title'])+'.</b> '+html.escape(M[code]['caption']),'CaptionNew')
 md.append('!['+M[code]['title']+'](../figures/'+code+'.png)\n')
def two(a,b):plot(a,236);plot(b,236)
def df(n,k=None):return pd.read_csv((O if k is None else R/f'gK{k}'/'outputs')/n)
def fmt(x,d=3):return 'unavailable' if not np.isfinite(x) else f'{x:.{d}f}'
raw=df('analysis_features.csv',5);main=raw[(raw.arm=='common')&(raw.formulation=='cumulative')&(raw.series=='main')];hi=main[main.load.eq(25)]
zs=df('ZT_features.csv');zh=zs[(zs.gk==5)&(zs.mapping=='dye_to_Pgap')&(zs.formulation=='cumulative')&(zs.series=='ZT')&(zs.load==25)]

para('Local–distal potassium buffering under stronger coupling reduction and ZT-associated model states','TitleNew')
para('<b>Twenty retained model astrocytes: 12 DH-like and 8 VH-like</b>','SubNew')
para('Two requested extensions are complete. First, effective gap permeability is reduced by one half while every Kir coefficient remains positive. The original zero-passive-current branch is compared with a separately declared positive passive potassium conductance. Second, author-deposited dye-coupling observations define three ZT-associated counterfactuals for the same twenty model implementations.')
para('<b>Main finding.</b> The stronger coupling change produces substantial profile displacement in both groups. The positive-passive branch retains active membrane uptake during partial Kir suppression. The ZT counterfactual predicts different regional changes under identical input, but their magnitude depends strongly on how tracer-accessible coupling is translated into an effective model parameter.')
table([['Component','Completed scope'],['Strong-coupling/pharmacology','2,560 records per passive branch; 5,120 total'],['ZT, mapping, preparation and pure-gap comparators','4,160 records'],['Production total','9,280 protocol records; repeated controls/mappings are not independent evidence'],['Plots','39 independent saved plots plus an offline linked 3-D viewer'],['Preserved','Original model source, baseline cell identities, prior files and manuscript']],[175,330])
para('Read the strong-coupling comparison first, then the observational source and ZT predictions. Section-specific tables retain all models, incomplete recovery flags and original denominators. This is a standalone model-analysis extension, not a new experimental fit.','SmallNew')

page('1. The intervention is now materially different')
para('The new MFA-like condition sets <b>Pgap′ = 0.5 Pgap</b>. It retains the prior spatial-conversion factor and midpoint shift so the requested increase in coupling reduction is isolated from an unrelated redesign. A pure Pgap-only comparator tests the alternative of changing just one parameter.')
table([['Quantity','CONTROL','MFA-like','MFA-like + Ba-like'],['Pgap factor','1','0.5','0.5'],['Spatial conversion factor','1','0.8669547693','0.8669547693'],['Midpoint shift (mM)','0','+8.888186122','+8.888186122'],['Remaining Kir factor','1','1','0.1'],['Passive gK, native coefficient','0 or5','same branch value','same branch value']],[180,105,110,110])
para('The nonzero Kir series is <b>1, 0.6, 0.3, 0.1, 0.03, 0.01</b>. No exact-zero Kir endpoint is included. Ten percent remaining Kir is a declared sensitivity setting, not a molecular estimate of barium efficacy. The same transformation is applied to both regions, with no post-drug model exclusion.')
para('The positive passive current already exists in the supplied model: <b>I<sub>K</sub> = g<sub>K</sub>(V−E<sub>K</sub>)</b>. Native gK=5 reuses an earlier model-demonstration choice. It is not measured by Kiani, and these descendants of the CONTROL-qualified models were not refitted or revalidated against voltage. The gK=0 branch provides the direct original-formulation comparator.')
para('The cumulative formulation is primary. Generic7200 uses the same compensated equations with a 7,200-s memory timescale. The existing original six-current calibrated exposures are also repeated as a separate arm. Their response units and reference geometry are not pooled with the new common-input experiment.')

page('2. Matched input, measured quantities and comparison scales')
para('The common pulse uses bath levels <b>5, 10, 12.5, 15, 20 and25mM</b>, ε=0.1s⁻¹, 20s preparation, 30s raised bath and150s after offset. Reservoir baseline is4.8mM. The actual exchange is ε(B−K<sub>o</sub>), not εB alone. The same entire input is used in each condition and ZT state.')
para('Integration is in milliseconds; figures report seconds. Baseline is the last5s mean before onset. End-window potassium is evaluated180s after onset. Matched no-input runs and a longer-preparation comparison keep initial relaxation separate from evoked kinetics.')
sub('A fixed baseline ruler')
para('The six-load burden representation contains log absolute peak, asinh positive exposure and signed endpoint residual. The kinetic representation contains log evoked amplitude, log25–75% rise time, log direct t1/e, log exposure and signed residual. A five-level10–25mM kinetic subprofile preserves all twenty models where low-load raw recovery is unavailable.')
para('Within-region/within-load CONTROL residual covariance is pooled with equal region and load weighting, standardized and shrunk20% toward its diagonal. The resulting ruler is fixed across drug conditions. Whole-cell distance is the square root of the mean matched-load squared, feature-normalized Mahalanobis distances. Maximum-load distance and sampled load-path length are also retained. Alternative shrinkage, whole-waveform and no-input-adjusted comparisons remain separate outputs.')
sub('The metrics answer different questions')
para('<b>Resistance:</b> paired displacement of each model from its own CONTROL profile. <b>Load robustness:</b> absolute slope of log EF against log amplitude or prescribed source amplitude, with the signed slope preserved. <b>Conditional recovery:</b> CONTROL-model predicted minus observed log t1/e. <b>Vulnerability analogue:</b> the negative slope of that residual against observed relative peak. The biological healthy-reference functions were not supplied and are not replaced by model fits.')
para('EF=accumulation/clearance=decay75–25/rise25–75. Direct t1/e is not fitted tau. Missing return crossings remain missing; biological confidence intervals and biological acceptance probabilities are not inferred from twenty model configurations.')

page('3. The stronger coupling reduction changes both groups')
plot('A02_paired_burden',330)
t=df('regional_paired_displacement_summary.csv',5);t=t[(t.arm=='common')&(t.formulation=='cumulative')&(t.block=='burden')&(t.domain=='six')]
table([['Contrast','DH median distance','VH median distance']]+[[q.replace('_BA',' + Ba'),fmt(t[t.condition.eq(q)].median_DH.iloc[0]),fmt(t[t.condition.eq(q)].median_VH.iloc[0])] for q in ['MFA','MFA_BA']],[240,132,133])
para('The positive-passive branch has substantial displacement in both regions. VH has the larger median under the combined condition, but the finite-ensemble resampling interval for the difference includes zero in this six-level comparison. Individual model heterogeneity remains visible; no universal regional resilience ordering is asserted. The no-passive branch produces the same broad pattern.')

page('4. Signed potassium changes explain the distances')
rows=[['Region / condition','Peak(mM)','t1/e(s)','Exposure(mM s)','EF']]
for reg in ['DH','VH']:
 for q in ['CONTROL','MFA','MFA_BA']:
  h=hi[(hi.region==reg)&(hi.condition==q)].median(numeric_only=True);rows.append([reg+' '+q.replace('_BA','+Ba'),fmt(h.absolute_peak),fmt(h.t1e),fmt(h.AUC,1),fmt(h.EF)])
table(rows,[180,80,75,95,75])
plot('A21_DH_waveforms',280)
para('At the25-mM challenge, halving coupling increases the median peak and exposure in both groups. Additional partial Kir suppression has little incremental median effect in DH and a larger incremental effect in VH. This is an interaction among complete retained implementations, not a single-parameter Kir causality estimate. Individual time courses and load profiles remain in the reporting tables.')

page('5. Positive passive current and nonzero Kir retain membrane transport')
two('A22_VH_waveforms','A11_flux_fraction')
para('With native gK=5 and10% Kir remaining, VH median local uptake supplies approximately54% of the signed75–25% disappearance at25mM, versus77% in CONTROL. The response is not the exact exchange-only equation that emerged at the old zero-Kir endpoint. DH fractions also change, and opposing fluxes can produce signed fractions outside0–1.')

page('6. EF and graded sensitivity remain complementary')
two('A07_EF','A13_graded_Kir')
para('The VH median absolute EF–peak slope is approximately0.048 in CONTROL,0.058 under the50% coupling intervention, and0.052 after partial Kir suppression. The earlier approach toward near-flat EF at almost absent local uptake is therefore not repeated as the primary new result. A flatter balance curve would still not, by itself, demonstrate improved regulation.')

page('7. Returning after parameter restoration is another test')
two('A14_restoration','A17_pure_gap')
para('At25mM, all12 DH-like and all8 VH-like models return and remain within5% of their matched CONTROL amplitude during follow-up after restoration. For the combined perturbation, median return times are11.21s(DH) and8.01s(VH). Parameters are restored at offset without resetting state. This is finite-window output recovery, not proof that every internal cumulative coordinate returns to its initial value.')

page('8. What Kiani provides for the ZT analysis')
para('The source article reports tracer coupling acrossZT3,ZT8 andZT15, a regional difference in Ba-sensitive current without a detected time effect, and a VH normalized Kir4.1 protein increase atZT15. These are different observations. The primary mapping therefore keeps functional Kir fixed, while using the observed tracer pattern to formulate an effective-coupling hypothesis [1].')
plot('Z01_coupling_data',290)
a=pd.read_csv(R/'evidence/coupling_group_centers.csv');table([['Region','ZT','Deposited records','Geometric mean count','Ratio to own ZT3']]+[[x.Region,int(x.Time),int(x.n),fmt(x.geomean,2),fmt(x.ratio_to_ZT3,6)] for _,x in a.iterrows()],[62,42,105,145,151])
para('The69 author-deposited records are used descriptively [2]. The ratios are computed from raw geometric means, not posterior medians or credible intervals. The experimental animal identities are not inferred from the CSV M column. The exact source bytes match their Git blob hash.','SmallNew')

page('9. The mapping is declared before examining potassium')
para('For region r and state z, define c(r,z)=geometric-mean coupled count at z divided by the corresponding ZT3 mean. The primary counterfactual is <b>Pgap<sub>i</sub>(z)=Pgap<sub>i</sub>(ZT3)c(r,z)</b>. Intrinsic Kir, gate midpoint/slope, geometry and conversion factors are otherwise fixed.')
para('This gives DH factors1,1.101253,1.271027 and VH factors1,0.872583,0.848465. It does not reinterpret dye-permeable network extent as a direct measurement of electrical permeability. Each group already has its ZT3 model contrast; the cross-region Kir fraction is not applied again.')
table([['Mapping','What changes','What it tests'],['Primary coupling','Pgap × c(r,z)','Electrical-coupling interpretation of tracer extent'],['Attenuated coupling','Pgap × sqrt(c(r,z))','Less-than-proportional electrical consequence'],['Redistribution capacity','alpha_s × c(r,z), Pgap fixed','The same tracer pattern represented as available transfer'],['Protein sensitivity, ZT15 only','VH Kir ×1.274 plus primary coupling','Hypothetical expression-to-function translation']],[135,170,200])
para('No quantitative ZT8 protein multiplier is supplied or invented. The paper does not show a detected temporal Ba-sensitive-current effect, so protein-proportional conductance is not the primary interpretation. Resting extracellular K is not imposed separately at the three ZTs.')
para('The three states are simulated independently from the stated initialization. Connecting a model’s points shows the consequences of three parameter hypotheses; it is not a12-hour continuous simulation, an intrinsic oscillator, or a same-cell longitudinal experiment.')

page('10. The requested three-dimensional potassium landscape')
plot('Z02_3D_kinetics',460)
para('The three axes are local pre-input potassium, peak potassium and log EF. Each connected triplet belongs to the same original model identity. Circle, triangle and square denoteZT3,ZT8 andZT15. This provides the requested joint view of baseline and kinetics without forcing one feature to stand for all three.')
para('The offline viewer exposes exact identifiers, parameter values, all six loads, both passive-current variants and the available mapping/formulation sensitivities. Its companion trace panel follows the selected experiment. A2-D fallback is available for browsers without WebGL.','SmallNew')

page('11. The effective-parameter picture')
plot('Z03_3D_parameters',460)
para('Pgap moves along the declared coupling direction while Kir and the local/spatial conversion ratio stay fixed. Marker colour gives the simulated log EF. The three-coordinate projection is not a complete parameterization of the model: geometry, leak, recruitment slope and other fixed properties also differ between model cells.')
para('The K outcome was not used to select a different parameter mapping for a preferred regional pattern. Every tested mapping and incomplete metric is retained in the outputs.')

page('12. DH-like potassium trajectories through the three states')
plot('Z04_DH_time_ZT',445)
para('Under the primary coupling hypothesis and identical25-mM input, DH median peak changes from8.625mM atZT3 to8.298mM atZT8 and7.846mM atZT15. Median direct t1/e changes from7.229s to7.061s and6.905s. Median EF changes from1.039 to1.057 and1.071. Changes in EF and absolute burden need not have the same sign or interpretation.')
para('These are predictions of altered coupling at fixed input. They are not a replay of the tissue observations, in which source timing, uptake mechanisms and other state-dependent effects can also differ.')

page('13. VH-like potassium trajectories through the three states')
plot('Z05_VH_time_ZT',445)
para('The primary VH coupling factor falls across the states. At25mM, median peak changes from10.887 to11.651 and11.809mM; direct t1/e from3.208 to3.454 and3.501s; and EF from0.728 to0.732 and0.735. The pre-input local concentrations are4.236,4.335 and4.355mM under the20-s preparation.')
para('The source paper reports the largest tissue K accumulation contrast atZT3 and increased DH accumulation later. The fixed-input, coupling-only mapping here does not reproduce that complete pattern. Its role is to quantify the coupling contribution, not silently compensate by fitting source or gate changes to the desired tissue result.')

page('14. Baseline, endpoint and peak are separate outputs')
two('Z06_baseline','Z08_peak')
para('Error bars are model interquartile ranges. They quantify spread among the fixed implementations, not biological confidence. The baseline is the local concentration achieved during preparation, while the nominal external reservoir remains4.8mM in every state. The endpoint plot is supplied separately because recovery to an observed-window value is not synonymous with equilibrium.')

page('15. Loading retains information beyond one circadian point')
two('Z09_recovery','Z10_EF')
para('All high-load records used here have the required recovery measures. Lower-load missingness is retained in the full atlas. Direct t1/e, fitted tau and EF have distinct definitions and can rank models differently. EF uses the same positive evoked-amplitude crossing windows in rise and decay; it is neither inverse tau nor a measure of a single transporter.')

page('16. All twenty EF profiles remain visible')
plot('Z11_EF_heatmap',365)
para('The fixed row order preserves model identity. The three blocks show the six identical bath levels at each state. Masked cells denote unavailable EF, not zero. This presentation makes weak, nonmonotonic or load-dependent changes visible without a surface interpolated between twenty selected parameter points.')
plot('Z12_mapping_sensitivity',190,False)
para('The lower panel compares complete-profile displacement fromZT3 toZT15 for alternative parameter mappings. Mapping the ratio into transfer capacity produces much smaller effects here than assigning it to electrical gap permeability.','CaptionNew')

page('17. Which conclusions depend on the source-to-model translation?')
two('Z12_mapping_sensitivity','Z14_protein_proxy')
para('The primary coupling interpretation yields the regional changes described above. Under the capacity-only mapping, the DH median25-mM peak is unchanged to the reported precision and VH changes by only about0.0024mM. With the separate ZT15 protein proxy, VH median peak is11.782mM instead of11.809mM. This limited median effect does not identify the contribution of Kir in every individual cell or operating condition.')
para('A tracer count, normalized protein signal and functional current are not interchangeable parameter measurements. The source-informed family of alternatives is therefore more informative than one apparently exact “circadian parameter set.”')

page('18. Preparation and formulation sensitivities')
two('Z13_preparation','Z17_formulation')
para('AtZT3 and25mM, extending preparation from20s to300s changes DH median pre-input K from4.100 to4.262mM and peak from8.625 to8.893mM. VH is less affected in these records. Thus the baseline is explicitly protocol dependent. The largest cumulative/generic7200 trajectory difference across all tested primary ZT records is approximately0.000735mM.')

page('19. Recovery references and the degeneracy-pair test')
two('A15_reference_support','A20_pair_criterion')
para('Only3 of48 available VH combined-condition model–load records lie within the relevant held-out CONTROL amplitude support. A region-level experimental-resilience conclusion would therefore be unjustified. Supported model-reference vulnerability slopes are exported; one remaining VH slope is not a regional sample. The exact healthy-animal reference objects remain [TO VERIFY].')
para('The predeclared strict baseline-near/mechanism-far criterion selects no pair in this twenty-model common-input panel. That outcome is retained. It is different from the established voltage-based degeneracy analysis in the larger original ensemble.')

page('20. Numerical checks, source preservation and next use')
checks=df('independent_numerical_checks.csv')
table([['Check','Outcome'],['Production records','9,280 complete; no inherited screening events in these runs'],['Independent comparison settings',str(len(checks))],['Largest checked extracellular K difference',f'{checks.max_Ko_error_mM.max():.3g}mM'],['CONTROL gK=0 versus previous report','520 matching records; identical checked feature values and missingness'],['Stringent check requiring a retry','ZT15/V8: physical-coordinate Radau budget; literal-G Radau succeeded'],['Report-only tests','See TEST_REPORT.md and test_run.txt for the final executed result']],[205,300])
para('Main runs use LSODA with rtol1e−8, atol1e−10, maximum step250ms and saved sampling100ms. Independent checks use tighter Radau or the literal cumulative coordinates, with their tolerances and retry status recorded. These comparisons validate numerical agreement for the checked settings, not empirical adequacy of the new state mappings.')
para('The original model code and baseline source records are included unchanged. Adding passive gK modifies the model variants explicitly. No data-defined labels, experimental covariance thresholds, or article prose were altered. The reporting ZIP excludes full trajectories; companion archives provide them for numerical auditing. Plotting and report commands use included compact tables only.')
sub('Sources and operational definitions')
para('[1] Kiani N, Abubakar K, Petanjek TL, Esclapez M, Ivanov A, Bernard C. Dorso-Ventral and Night-Day Regulation of Extracellular K+ Dynamics in Mouse Hippocampal Astrocytes. Glia.2026;74:e70201. doi:10.1002/glia.70201. Relevant locations: Figure2/section3.2.1; Figure3G/section3.2.2.3; Figure4D/section3.2.3.','SmallNew')
para('[2] Author repository: Nari-KIANI/Glia_3740732_Data, Coupling.csv. Exact verified blob:0ef7f3bfe8f96d344ee103b59d014e3a939c6386. Raw descriptive mapping and hash record are supplied under evidence/. No primary article graphic is reproduced in this report.','SmallNew')
para('[3] Supplied detailed Pipeline2 handoff: definitions of EF, conditional healthy-reference recovery, robustness and vulnerability. The matched-input model study preserves these signs while explicitly labelling model-reference analogues.','SmallNew')
para('[4] Existing K_Profile_Robustness archive and prior model-demonstration documentation: retained20 implementations, numerical equations, current normalization and previous native passive-gK=5 demonstration. These do not supply a biological estimate of gK.','SmallNew')
para('<b>Use of this extension.</b> The stronger intervention asks how far each retained phenotype moves when coupling is substantially reduced but local current remains active. The ZT analysis asks how recorded changes in accessible network extent could influence the same implementations. Neither experiment selects new sources or asserts that a unique circadian mechanism has been identified.')

def footer(c,doc):
 c.saveState();c.setFont('DS',8);c.setFillColor(colors.HexColor('#53616b'));c.drawString(42,24,'Astrocyte K buffering | stronger coupling and ZT model hypotheses');c.drawRightString(553,24,str(doc.page));c.restoreState()
doc=SimpleDocTemplate(str(R/'K50_NonzeroKir_ZT_Report.pdf'),pagesize=(595.28,841.89),leftMargin=43,rightMargin=43,topMargin=42,bottomMargin=42,title='Stronger coupling and ZT-associated potassium dynamics',author='Article1 model analysis')
doc.build(story,onFirstPage=footer,onLaterPages=footer)
(REP/'Report_Text.md').write_text('\n'.join(md))

# Vector books: two panels per page, or one full-size 3-D panel. Captions retain exact source roles.
def ascii_text(s):
 for x,y in [('α','alpha'),('ε','epsilon'),('τ','tau'),('→','->'),('–','-'),('−','-'),('×','x'),('²','2'),('⁺','+')]:s=s.replace(x,y)
 return s

def figure_book(name,codes,one=False):
 out=fitz.open();step=1 if one else 2
 for ii in range(0,len(codes),step):
  p=out.new_page(width=595.28,height=841.89);p.insert_text((37,27),name.replace('_',' '),fontsize=12)
  for jj,code in enumerate(codes[ii:ii+step]):
   y=50+jj*376;box=fitz.Rect(37,y,558,y+(595 if one else 277))
   src=fitz.open(F/(code+'.pdf'));p.show_pdf_page(box,src,0,keep_proportion=True)
   text=code+' | '+M[code]['title']+'. '+M[code]['caption'];cy=y+(610 if one else 284)
   status=p.insert_textbox(fitz.Rect(37,cy,558,cy+(110 if one else 77)),ascii_text(text),fontsize=8.3,fontname='helv',lineheight=1.2)
   if status<0:raise RuntimeError('Caption did not fit:'+code)
  p.insert_text((37,824),'Saved model results | all source tables in figure_manifest.csv',fontsize=8);p.insert_text((540,824),str(len(out)),fontsize=8)
 out.save(R/(name+'.pdf'),garbage=4,deflate=True)
figure_book('Strong_Coupling_Figures',['A02_paired_burden','A03_paired_recovery','A05_peak','A06_t1e','A07_EF','A09_exposure','A11_flux_fraction','A08_EF_robustness','A12_graded_gap','A13_graded_Kir','A14_restoration','A17_pure_gap','A21_DH_waveforms','A22_VH_waveforms'])
figure_book('ZT_Model_Figures',['Z02_3D_kinetics','Z03_3D_parameters','Z04_DH_time_ZT','Z05_VH_time_ZT','Z15_DH_EF_surface','Z16_VH_EF_surface'],True)
used={'A02_paired_burden','A03_paired_recovery','A05_peak','A06_t1e','A07_EF','A09_exposure','A11_flux_fraction','A08_EF_robustness','A12_graded_gap','A13_graded_Kir','A14_restoration','A17_pure_gap','A21_DH_waveforms','A22_VH_waveforms','Z02_3D_kinetics','Z03_3D_parameters','Z04_DH_time_ZT','Z05_VH_time_ZT','Z15_DH_EF_surface','Z16_VH_EF_surface'}
figure_book('Supplementary_Figures',[c for c in M if c not in used])
for nm in ['K50_NonzeroKir_ZT_Report','Strong_Coupling_Figures','ZT_Model_Figures','Supplementary_Figures']:
 print(nm,len(fitz.open(R/(nm+'.pdf'))),'pages')
