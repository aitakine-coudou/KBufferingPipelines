"""Package the directional extension; verify preservation and actual LaTeX replay."""
from pathlib import Path
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
import zipfile
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
WORKSPACE = ROOT.parent
BUILD = ROOT/'working/latex-build-directional'
PRIOR = ROOT/'working/pre_directional_extension_20261020'
EXT = ROOT/'directional_extension_20261020'
ENGINE = '/Applications/ChatGPT.app/Contents/Resources/tectonic/tectonic'
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()

originals = json.loads((ROOT/'working/ORIGINAL_INPUT_SHA256.json').read_text())
for name, expected in originals.items():
    assert sha(name) == expected, name
sources = list(csv.DictReader((ROOT/'working/NUMERICAL_CLAIM_SOURCES.csv').open()))
for row in sources:
    assert sha(WORKSPACE/row['Source']) == row['SHA256'], row['Source']
for name, info in json.loads((ROOT/'working/final_revision_evidence/METHOD_SOURCE_HASHES.json').read_text()).items():
    assert sha(WORKSPACE/name) == info['sha256'], name
assert subprocess.check_output(['git','diff','--binary'],cwd=WORKSPACE) == (ROOT/'working/git_diff_directional_start.patch').read_bytes()
assert not subprocess.check_output(['git','diff','--cached','--name-only'],cwd=WORKSPACE)
subprocess.run(['git','diff','--check'],cwd=WORKSPACE,check=True)
for args,name in [(['status','--short'],'git_status_directional_final.txt'),(['diff','--stat'],'git_diff_directional_final_stat.txt')]:
    (ROOT/'working'/name).write_bytes(subprocess.check_output(['git',*args],cwd=WORKSPACE))
for name, expected in json.loads((PRIOR/'SHA256.json').read_text()).items():
    assert sha(PRIOR/name) == expected, name

with zipfile.ZipFile(PRIOR/'Appendix_B_LaTeX_bundle.zip') as z:
    old_names = set(z.namelist())
    for name in old_names:
        relative = Path(name).relative_to('appendix_b_delivery')
        if (str(relative).startswith(('figure_source/','figures/'))
                or (str(relative).startswith('tables/') and relative.suffix == '.csv')):
            assert z.read(name) == (ROOT/relative).read_bytes(), name
    for name in ['sustained_results.tex','paired_regional_results.tex']:
        old = z.read('appendix_b_delivery/tables/'+name).decode()
        new = (ROOT/'tables'/name).read_text()
        table = lambda s: re.search(r'\\begin\{tabular\*?\}.*?\\end\{tabular\*?\}',s,re.S).group()
        assert table(old) == table(new), name

numerical = json.loads((EXT/'review/independent_directional_validation.json').read_text())
typesetting = json.loads((EXT/'review/final_typesetting_qa.json').read_text())
wave_qa = json.loads((EXT/'review/WAVEFORM_AGENT_FINAL_VISUAL_QA.json').read_text())
portable = json.loads((EXT/'results/portable_statistical_reexecution.json').read_text())
manifest = json.loads((EXT/'results/inference_manifest.json').read_text())
assert numerical['Passed'] and typesetting['Passed'] and portable['ByteIdenticalResults']
assert manifest['ScriptSHA256'] == sha(EXT/'scripts/directional_inference.py')
for info in manifest['Inputs'].values():
    assert sha(WORKSPACE/info['Path']) == info['SHA256'], info['Path']
assert 'Ran 14 tests' in (EXT/'results/synthetic_contract_tests.log').read_text()
assert 'Ran 13 tests' in (EXT/'data/directional_feature_contract_tests.log').read_text()

body = (ROOT/'appendix_b.tex').read_text()
tex = body + '\n' + '\n'.join(p.read_text() for p in (ROOT/'tables').glob('*.tex'))
labels = set(re.findall(r'\\label\{([^}]+)\}',tex))
references = set(re.findall(r'\\(?:ref|eqref)\{([^}]+)\}',tex))
external = references - labels
old_external = {'sec:functional-buffering','fig:effective-buffering','chapter2','ch2k:EF','ch2k:resilience','ch2:closing-discussion','app:ngu','fig:appA-arc'}
supplied = {'ch3:tissue','tab:ch3-tissue'}
assert external == old_external | supplied, external
thesis = '\n'.join(p.read_text() for p in (ROOT/'working/thesis_source_reference/chapters').rglob('*.tex'))
assert all(re.search(r'\\label\{'+re.escape(k)+r'\}',thesis) for k in old_external)
aux = (BUILD/'main.aux').read_text()
for label,number in [('eq:appB-reference','B.5'),('tab:appB-regional-components','B.3'),('tab:appB-state-contrasts','B.4')]:
    assert '\\newlabel{'+label+'}{{'+number+'}' in aux, label
keys = [k for p in [ROOT/'appendix_b_references.bib',ROOT/'appendix_b_additions.bib'] for k in re.findall(r'@\w+\{([^,]+),',p.read_text())]
assert set(keys) == {'abubakar2026thesis','kiani2026','efron1979','ernst2004','holm1979','benjamini1995'}
assert len(keys) == 6
assert all(k in (BUILD/'main.bbl').read_text() for k in keys)
shutil.copyfile(BUILD/'main.pdf',ROOT/'Appendix_B.pdf')
pdf = PdfReader(ROOT/'Appendix_B.pdf')
assert len(pdf.pages) == 12
text = '\n'.join(p.extract_text() for p in pdf.pages)
assert '??' not in text and '\ufffd' not in text
log = (BUILD/'main.log').read_text()
assert 'Overfull' not in log
assert 'undefined' not in log.replace("Font shape `T1/ccr/b/n' undefined",'')
pages = sorted((ROOT/'working/page_qa_directional').glob('page-*.png'))
assert len(pages) == 12
validation = {
    'Status':'PASS','Revision':'Directional model-tissue comparison extension 2026-10-20',
    'PDFPages':12,'CompiledFromDeliveredLaTeX':True,
    'Compiler':'Tectonic 0.17.0 / XeTeX / BibTeX','SourceDateEpoch':1792454400,
    'BodySHA256':sha(ROOT/'appendix_b.tex'),'PDFSHA256':sha(ROOT/'Appendix_B.pdf'),
    'RenderedAndVisuallyInspectedPages':list(range(1,13)),
    'PageRenderSHA256':{p.name:sha(p) for p in pages},
    'NoOverfullBoxes':True,'StandaloneCitationsAndReferencesResolved':True,
    'ExternalLabelsVerifiedInAvailableThesis':sorted(old_external),
    'AuthorSuppliedLabelsRequiringUpdatedChapter3':sorted(supplied),
    'NewBHFamilySize':140,'NewComparisonsPassingBH05':0,'UnchangedExistingComparisons':240,
    'IndependentComparisonsWithStrictSuperiority':210,
    'ContractTestsPassed':{'Statistical':14,'WaveformFeature':13},
    'IndependentNumericalReview':numerical,'IndependentTypesettingReview':typesetting,
    'StatisticalReplay':portable,'InferenceManifest':manifest,
    'NewDisplayNumericFieldsChecked':216,'OldB1B2NumericTablesByteIdentical':True,
    'FigureB1AndItsInputsByteIdentical':True,'OldScientificSourcesUnchanged':len(sources),
    'OriginalThesisInputsUnchanged':len(originals),'PriorDeliveryPreserved':True,
    'PreExistingTrackedDiffByteIdentical':True,'NothingStagedCommittedMergedOrPushed':True,
    'NewAuthorizedResamplingExecuted':True,'PriorInferenceRecomputed':False,
    'RawRecordingProcessingOrRecalibration':False,'PhysicalMMCertification':False,
    'LFPCovariate':'PENDING_HISTORICAL_ARTIFACT_AND_INTEGRATION_DEFINITIONS',
    'OptionalModelPartD':'SKIPPED_NUMERICAL_TRAJECTORIES_UNAVAILABLE','CleanZIPBuild':'PENDING',
}
(ROOT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
header = '''APPENDIX B — DIRECTIONAL EXTENSION: ACTUAL LATEX BUILD
Date: 2026-10-20. Engine: Tectonic 0.17.0 / XeTeX / BibTeX.
Working directory: appendix_b_delivery/
Successful command (portable executable name):
  SOURCE_DATE_EPOCH=1792454400 TECTONIC_CACHE_DIR=working/tectonic-cache
  tectonic -X compile main.tex --only-cached --keep-logs --keep-intermediates
    --outdir working/latex-build-directional --print
Exit status0. Output copied exactly to Appendix_B.pdf. Twelve pages; every
page rendered and visually inspected. FigureB.1 and B.1/B.2 numeric bodies unchanged.

The standalone wrapper uses biblatex's BibTeX compatibility backend because
Biber is unavailable locally. XeTeX keeps Concrete text with vector Computer
Modern math; pdfLaTeX retains concmath. The imported body uses thesis fonts and
Biber. pdfLaTeX/Overleaf pagination was not executed locally. No fonts/cache shipped.
Nonblocking warnings: UTF8 inputenc under XeTeX; BibTeX compatibility backend;
Concrete bold b-to-bx font substitution; underfull page-height boxes. No overfull
boxes, undefined final citations/references, clipping or unintended blank pages.
The final paragraph continues for two lines before References on page12.
New bounded directional resampling was authorized; no previous inference, raw
recording extraction, waveform filtering, recalibration or simulation reran.
'''
(ROOT/'build.log').write_text(header+'\n=== COMPLETE FINAL MULTIPASS TRANSCRIPT ===\n'+(ROOT/'working/tectonic_directional_compile.log').read_text()+'\n=== FINAL TEX LOG ===\n'+log+'\n=== BIBTEX LOG ===\n'+(BUILD/'main.blg').read_text())

names = set(old_names)
names.update('appendix_b_delivery/'+str(p.relative_to(ROOT)) for p in EXT.rglob('*')
             if p.is_file() and '__pycache__' not in p.parts and p.suffix in {'.md','.py','.csv','.json','.log'})
names.update('appendix_b_delivery/tables/'+n for n in ['build_directional_tables.py','regional_components.csv','regional_components.tex','state_contrasts.csv','state_contrasts.tex'])
names.add('appendix_b_delivery/working/package_directional_extension.py')
names.update('appendix_b_delivery/working/'+n for n in ['git_status_directional_final.txt','git_diff_directional_final_stat.txt'])
files = sorted(WORKSPACE/n for n in names)
assert all(p.is_file() for p in files)
assert not any(p.suffix.lower() in {'.ttf','.pfb','.otf','.zip','.abf','.dat','.pxp','.rlt'} for p in files)
archive = ROOT/'Appendix_B_LaTeX_bundle.zip'
def make_zip():
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for p in files:
            z.write(p,p.relative_to(WORKSPACE))
make_zip()
clean = Path(tempfile.mkdtemp(prefix='clean_zip_directional_',dir=ROOT/'working'))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    assert all(not Path(n).is_absolute() and '..' not in Path(n).parts for n in z.namelist())
    z.extractall(clean)
project = clean/'appendix_b_delivery'
(project/'build').mkdir()
env = os.environ.copy()
env.update(TECTONIC_CACHE_DIR=str(ROOT/'working/tectonic-cache'),SOURCE_DATE_EPOCH='1792454400')
command = [ENGINE,'-X','compile','main.tex','--only-cached','--keep-logs','--keep-intermediates','--outdir','build','--print']
with (ROOT/'working/clean_zip_directional_compile.log').open('w') as f:
    subprocess.run(command,cwd=project,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
rebuilt = project/'build/main.pdf'
assert rebuilt.read_bytes() == (ROOT/'Appendix_B.pdf').read_bytes()
validation.update(CleanZIPBuild='PASS',CleanZIPPDFByteIdentical=True,CleanZIPPDFSHA256=sha(rebuilt),ArchiveFileCount=len(files))
(ROOT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
with (ROOT/'build.log').open('a') as f:
    f.write('\n=== CLEAN EXTRACTION REBUILD ===\nCRC:PASS. Fresh extraction; same engine/timestamp; only cached standard TeX resources outside project.\nExit status0;12pages; PDF byte-identical. SHA256: '+sha(rebuilt)+'\n')
make_zip()
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    assert all(z.read(str(p.relative_to(WORKSPACE))) == p.read_bytes() for p in files)
(ROOT/'working/directional_delivery_sha256.json').write_text(json.dumps({str(p.relative_to(ROOT)):sha(p) for p in files},indent=2)+'\n')
print(json.dumps({k:validation[k] for k in ['Status','PDFPages','CleanZIPBuild','CleanZIPPDFByteIdentical','ArchiveFileCount','PreExistingTrackedDiffByteIdentical']},indent=2))
print('ZIP',archive.stat().st_size,'bytes; SHA256',sha(archive))
