from pathlib import Path
import datetime,difflib,hashlib,json,platform,re,shutil,subprocess,sys
import numpy,pandas,scipy,matplotlib,sklearn
root=Path.cwd();run=Path(Path('/tmp/pipeline2_r9_current').read_text().strip());prov=run/'provenance';delivery=run/'10_delivery'
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as stream:
  for block in iter(lambda:stream.read(1024*1024),b''):h.update(block)
 return h.hexdigest()
before=json.loads((prov/'source_start_sha256.json').read_text())
paths=[p for d in [root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src',root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts',root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests'] for p in d.rglob('*.py')]
current={str(p.relative_to(root)):sha(p) for p in paths};new=sorted(set(current)-set(before));changed=sorted(p for p in set(current)&set(before) if current[p]!=before[p]);deleted=sorted(set(before)-set(current))
assert not deleted and len(new)==21 and changed==['extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/historical_zt3.py','extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/metric_eligibility.py'],(new,changed,deleted)
inventory=[];diff=[];oldroot=root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_zt3_excel_comparison_r8_20261017T002806Z/provenance/source_snapshot'
for name in new+changed:
 path=root/name;old=oldroot/name
 if name in changed:assert sha(old)==before[name]
 previous=old.read_text().splitlines(keepends=True) if name in changed else []
 text=path.read_text().splitlines(keepends=True)
 patch=list(difflib.unified_diff(previous,text,fromfile='a/'+name if previous else '/dev/null',tofile='b/'+name))
 diff.append('diff --git a/'+name+' b/'+name+'\n'+''.join(patch))
 inventory.append(dict(Path=name,Change='NEW' if name in new else 'MODIFIED',BeforeSHA256=before.get(name,''),AfterSHA256=current[name],LinesBefore=len(previous),LinesAfter=len(text)))
pandas.DataFrame(inventory).to_csv(prov/'R9_CHANGED_SOURCE_TEST_INVENTORY.csv',index=False)
(prov/'R9_TASK_DIFF.patch').write_text('\n'.join(diff))
(prov/'source_final_sha256.json').write_text(json.dumps(current,indent=2))
snapshot=prov/'source_final_snapshot';snapshot.mkdir()
for path in paths:
 target=snapshot/path.relative_to(root);target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(path,target)
for folder in [root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/config',root/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config',root/'updated_handover']:
 for path in folder.iterdir():
  if path.is_file() and path.suffix in {'.csv','.json','.md'}:
   target=snapshot/path.relative_to(root);target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(path,target)
for path in [root/'AGENTS.md',root/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/requirements.txt']:
 target=snapshot/path.relative_to(root);target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(path,target)
helpers=prov/'root_executed_helpers';helpers.mkdir()
for name in ['pipeline2_r9_initialize.py','pipeline2_r9_stage.py','pipeline2_r9_report.py','pipeline2_r9_report_finish.py','pipeline2_r9_finalize.py']:
 shutil.copyfile(Path('/tmp')/name,helpers/name)
(prov/'environment_final.json').write_text(json.dumps({'Python':sys.version,'Executable':sys.executable,'Platform':platform.platform(),'numpy':numpy.__version__,'pandas':pandas.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__,'scikit-learn':sklearn.__version__,'BaseSeed':20261017,'AnimalBootstrap':20000,'ReferenceBootstrap':20000,'PermutationMonteCarloCap':100000,'BayesianDraws':50000},indent=2))

# Byte-level preservation of every raw parent referenced by current sources
# or recorded R9 input manifests. Hashing does not decode recordings.
t=pandas.read_csv(run/'05_corrected_database/trial_features.csv',low_memory=False);expected={}
def add(path,digest):
 if pandas.isna(path) or pandas.isna(digest):return
 p=Path(str(path));p=p if p.is_absolute() else root/p
 if str(p).startswith(str(root/'Kabeer_data')+'/'):
  previous=expected.setdefault(str(p),str(digest));assert previous==str(digest),('Conflicting expected raw hash',p)
for filecol,hashcol in [('SourceFile','SourceSHA256'),('PXPFile','PXPFileSHA256')]:
 for p,h in t[[filecol,hashcol]].drop_duplicates().itertuples(index=False,name=None):add(p,h)
for path in run.rglob('input_sha256.csv'):
 d=pandas.read_csv(path)
 if {'Path','SHA256'}<=set(d):
  for p,h in d[['Path','SHA256']].itertuples(index=False,name=None):add(p,h)
rawchecks=[]
for p,h in sorted(expected.items()):
 actual=sha(p);assert actual==h,('Raw/source byte mismatch',p)
 rawchecks.append({'Path':p,'SHA256':actual,'MatchesRecordedInput':True})
pandas.DataFrame(rawchecks).to_csv(prov/'RAW_SOURCE_PRESERVATION_FINAL.csv',index=False)
prior={}
for name in json.loads((prov/'prior_delivery_start.json').read_text()):
 parent=run.parent/name;m=json.loads((parent/'DELIVERY_SHA256.json').read_text());bad=[r for r,h in m.items() if not(parent/r).exists() or sha(parent/r)!=h];assert not bad,(name,bad)
 prior[name]={'Entries':len(m),'Mismatches':bad}
(prov/'prior_delivery_final.json').write_text(json.dumps(prior,indent=2))
for name in ['EXTRACTION_TABLES_FROZEN_SHA256.json','SUPPORTED03_TABLES_FROZEN_SHA256.json']:
 m=json.loads((prov/name).read_text())
 # Manifests use explicit absolute keys or run-relative paths.
 for p,h in m.items():
  if isinstance(h,str) and re.fullmatch('[a-f0-9]{64}',h):
   path=Path(p);path=path if path.is_absolute() else run/path
   assert sha(path)==h,(name,p)

git={}
for command,name in [(['git','status','--short'],'git_status_final.txt'),(['git','diff','--stat'],'git_diff_final.stat'),(['git','diff','--check'],'git_diff_check_final.txt'),(['git','diff'],'git_diff_final.patch'),(['git','diff','--cached','--name-only'],'git_cached_final.txt')]:
 result=subprocess.run(command,text=True,capture_output=True);assert result.returncode==0,(command,result.stderr);(prov/name).write_text(result.stdout)
assert not(prov/'git_cached_final.txt').read_text().strip()
git['Branch']=subprocess.check_output(['git','branch','--show-current'],text=True).strip();git['HEAD']=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()
assert subprocess.run(['git','merge-base','--is-ancestor','00e47d1','HEAD']).returncode==0
git.update(ProtectedBaseline='00e47d1',BaselineIsAncestor=True,StagedPaths=[],Committed=False,Pushed=False)
(prov/'GIT_FINAL_STATE.json').write_text(json.dumps(git,indent=2))
source_lines=['# R9 source/test review inventory','',f'Branch: `{git["Branch"]}`; HEAD: `{git["HEAD"]}`. Existing unrelated tracked modifications were present at task start and remain unstaged. Current-task changes:21 new files and two existing admission helpers. No files were removed.','',f'[Focused textual diff]({prov/"R9_TASK_DIFF.patch"}); [complete Git status]({prov/"git_status_final.txt"}); [tracked diff stat]({prov/"git_diff_final.stat"}).','']
source_lines+=['- `'+r['Path']+'` — '+r['Change'] for r in inventory]
source_lines+=['','The two helper diffs preserve the ZT3 default and expose an explicit allowed_zts scope; no existing waveform equation or scientific threshold changed. The inference numerical correction is confined to new R9 code.','',f'Selected final tests:152 passed +20 subtests. Isolated ingress:30 passed +154 subtests. The unused legacy manifold oracle still fails unsuppressed. [Logs]({prov}).','']
(delivery/'SOURCE_TEST_REVIEW.md').write_text('\n'.join(source_lines))

report=root/'handover/PIPELINE2_FULL_ADVANCED_R9_REPORT.md'
with report.open('a') as f:f.write(f'\n[Exact changed source/test inventory and focused textual diff]({delivery/"SOURCE_TEST_REVIEW.md"}). Branch `{git["Branch"]}`, HEAD `{git["HEAD"]}`; baseline00e47d1 is an ancestor. Git diff check is clean and the index is empty.\n')
shutil.copyfile(report,delivery/'SCIENTIFIC_REPORT.md')
quality=run/'07_matched_reference/final/reference_interval_quality.csv';shutil.copyfile(quality,delivery/quality.name)
links=[]
for doc in [report,run/'README.md',run/'SOURCE_DECISIONS.md']:
 for target in re.findall(r'\]\((/[^)]+)\)',doc.read_text()):
  path=Path(target.strip('<>'));assert path.exists(),('Broken local link',doc,target);links.append({'Document':str(doc),'Target':str(path),'Exists':True})
pandas.DataFrame(links).to_csv(prov/'REPORT_LOCAL_LINK_CHECK.csv',index=False)
figureqa=json.loads((run/'09_figures/FINAL_FIGURE_QA.json').read_text())
print('FIGURE_QA',json.dumps(figureqa)[:1000])
validation=json.loads((run/'08_independent_validation/FINAL_VALIDATION_COMPLETE.json').read_text());assert validation['Status']=='PASS'
refvalidation=json.loads((run/'08_independent_validation/FINAL_REFERENCE_VALIDATION.json').read_text());assert refvalidation['Status']=='PASS'
status={'Status':'ADVANCED_ANALYSIS_EXECUTED_WITH_EXPLICIT_SCIENTIFIC_QUALIFICATIONS','RunID':run.name,'CompletedUTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'AnimalsRepresented':45,'AnimalRegionsPerDomain':88,'MetricSlots':16192,'EstimableMetricSlots':15183,'ScalarMetrics':23,'EstimatedChallengeFits':1022,'MatchedResilienceProtocolSlots':327,'VulnerabilityAnimalRegionEstimates':69,'ExploratoryNestedDistances':32,'Figures':20,'PhysicalCalibrationCertified':False,'Final45AnimalPhysicalGO':False,'DatabaseValidation':'PASS','ReferenceValidation':'PASS','RawSourceFilesByteVerified':len(rawchecks),'PriorDeliveryChecks':prior,'NewSourceTestFiles':21,'ExistingHelpersModified':changed,'ScientificSuite':{'Passed':152,'SubtestsPassed':20},'IngressSuite':{'Passed':30,'SubtestsPassed':154},'UnusedLegacyManifoldOracle':'FAILED_UNSUPPRESSED_NOT_USED_BY_R9','Git':git,'ActiveFigures':['09_figures/main','09_figures/reference_v2','09_figures/sensitivity_v2'],'FinalPrimarySources':'03_supported_extension','FinalAnalysis':'05_corrected_database','FinalReference':'07_matched_reference/final','FinalNestedManifold':'07_matched_reference/nested_manifold_final','InitialDiagnosticOnly':['04_advanced_database','07_matched_reference/main'],'RemainingLimitations':['Physical solution/reference transfer uncertified','22 historical and1 voltage source states rejected','250424 VH low-frequency historical primary states missing','250127 edits retain metric-specific restrictions','Sparse matched-reference support and conditional valid-refit intervals','Legacy cache/manifold paths not certified']}
(run/'FINAL_STATUS.json').write_text(json.dumps(status,indent=2))
(prov/'FINALIZATION_COMMAND.json').write_text(json.dumps({'Command':[sys.executable,'-B',str(Path('/tmp/pipeline2_r9_finalize.py'))],'FinalizationScriptSHA256':sha('/tmp/pipeline2_r9_finalize.py'),'FinishedUTC':status['CompletedUTC']},indent=2))
tableinventory=[]
for folder in ['05_corrected_database','06_sensitivities/final','07_matched_reference/final','07_matched_reference/nested_manifold_final','10_delivery']:
 for p in sorted((run/folder).rglob('*.csv')):
  tableinventory.append({'Path':str(p.relative_to(run)),'Bytes':p.stat().st_size,'SHA256':sha(p)})
pandas.DataFrame(tableinventory).to_csv(delivery/'FINAL_TABLE_SHA256.csv',index=False)
manifest={str(p.relative_to(run)):sha(p) for p in sorted(run.rglob('*')) if p.is_file() and p.name!='DELIVERY_SHA256.json' and 'mpl' not in p.parts and '__pycache__' not in p.parts}
(run/'DELIVERY_SHA256.json').write_text(json.dumps(manifest,indent=2))
assert all(sha(run/p)==h for p,h in manifest.items())
print('FINAL_DELIVERY',len(manifest),'files; manifestSHA256',sha(run/'DELIVERY_SHA256.json'))
print('RAW_SOURCE_PRESERVED',len(rawchecks),'PRIOR_DELIVERIES',prior)
print('GIT',git)
print((prov/'git_status_final.txt').read_text())
print((prov/'git_diff_final.stat').read_text())
print('DIFF_CHECK_CLEAN; INDEX_EMPTY; NO_COMMIT')
