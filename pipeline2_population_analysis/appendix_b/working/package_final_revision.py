"""Bounded document packaging and transcription checks; no scientific rerun."""
from pathlib import Path
import csv
import hashlib
import json
import os
import re
import subprocess
import tempfile
import zipfile
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
WORKSPACE = ROOT.parent
BUILD = ROOT/'working/latex-build-final-revision'
EVIDENCE = ROOT/'working/final_revision_evidence'
PRIOR = ROOT/'working/pre_final_revision_20261020'
ENGINE = '/Applications/ChatGPT.app/Contents/Resources/tectonic/tectonic'
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()

# Verify protected inputs and the author's pre-existing working tree.
originals = json.loads((ROOT/'working/ORIGINAL_INPUT_SHA256.json').read_text())
for name, expected in originals.items():
    assert sha(name) == expected, name
sources = list(csv.DictReader((ROOT/'working/NUMERICAL_CLAIM_SOURCES.csv').open()))
for row in sources:
    assert sha(WORKSPACE/row['Source']) == row['SHA256'], row['Source']
for name, info in json.loads((EVIDENCE/'METHOD_SOURCE_HASHES.json').read_text()).items():
    assert sha(WORKSPACE/name) == info['sha256'], name
assert subprocess.check_output(['git','diff','--binary'],cwd=WORKSPACE) == (ROOT/'working/git_diff_revision_start.patch').read_bytes()
assert not subprocess.check_output(['git','diff','--cached','--name-only'],cwd=WORKSPACE)
subprocess.run(['git','diff','--check'],cwd=WORKSPACE,check=True)
(ROOT/'working/git_status_revision_final.txt').write_bytes(subprocess.check_output(['git','status','--short'],cwd=WORKSPACE))
(ROOT/'working/git_diff_revision_final_stat.txt').write_bytes(subprocess.check_output(['git','diff','--stat'],cwd=WORKSPACE))
prior_hashes = json.loads((PRIOR/'SHA256.json').read_text())
for name, expected in prior_hashes.items():
    assert sha(PRIOR/name) == expected, name
with zipfile.ZipFile(PRIOR/'Appendix_B_LaTeX_bundle.zip') as z:
    preserved = [n for n in z.namelist() if '/tables/' in n and n.endswith('.csv')]
    preserved += ['appendix_b_delivery/figure_source/'+n for n in ['processed_curves.npz','group_centers.csv','panel_actual_n.csv']]
    for name in preserved:
        assert z.read(name) == (WORKSPACE/name).read_bytes(), name

review = json.loads((EVIDENCE/'numerical_review.json').read_text())
assert review['Status']=='PASS' and review['FieldChecksPassed']==268
figure = json.loads((EVIDENCE/'FIGURE_B1_FINAL_REVISION_CHECKS.json').read_text())
assert figure['AllPackagedInputBytesIdenticalToPreviousDeliveredZIP']
assert figure['AllAcceptedCoordinatesStrictlyWithinVerticalLimits']
assert figure['CommonVerticalLimits']==[-3.0,9.0]
assert sha(ROOT/'figures/figure_b1.pdf')==figure['NewFigurePDFSHA256']
manifest = json.loads((ROOT/'figure_source/FIGURE_B1_EXPORT_MANIFEST.json').read_text())
for name, expected in manifest['FilesSHA256'].items():
    assert sha(ROOT/name)==expected,name

# Verify display transcription, without calculating a statistical result.
regional = list(csv.DictReader((ROOT/'tables/paired_regional_results.csv').open()))
source_regional = list(csv.DictReader((EVIDENCE/'paired_regional_10Hz30_compact.csv').open()))
assert regional==source_regional
regional_tex=(ROOT/'tables/paired_regional_results.tex').read_text()
assert '1.0004' in regional_tex and '0.813' in regional_tex
assert [int(r['NPairedAnimals']) for r in regional]==[7,5,8,7,5,10]
assert all(float(r[k])>.05 for r in regional for k in ['EF_HolmP','T1e_BHP'])

body=(ROOT/'appendix_b.tex').read_text()
assert all(word not in body for word in ['existing noise criterion','estimand','No reference-score significance test is added','finite score can remain available'])
local_labels=set(re.findall(r'\\label\{([^}]+)\}',body+'\n'+(ROOT/'tables/sustained_results.tex').read_text()+'\n'+regional_tex))
references=set(re.findall(r'\\(?:ref|eqref)\{([^}]+)\}',body))
external=references-local_labels
expected_external={'sec:functional-buffering','fig:effective-buffering','chapter2','ch2k:EF','ch2k:resilience','ch2:closing-discussion','app:ngu','fig:appA-arc'}
assert external==expected_external,external
thesis_source='\n'.join(p.read_text() for p in (ROOT/'working/thesis_source_reference/chapters').rglob('*.tex'))
assert all(re.search(r'\\label\{'+re.escape(key)+r'\}',thesis_source) for key in external)
aux=(BUILD/'main.aux').read_text()
assert r'\newlabel{eq:appB-reference}{{B.5}' in aux
bibs=[ROOT/'appendix_b_references.bib',ROOT/'appendix_b_additions.bib']
keys=[k for p in bibs for k in re.findall(r'@\w+\{([^,]+),',p.read_text())]
assert len(keys)==len(set(keys))==6
citations=set(k.strip() for group in re.findall(r'\\(?:paren|text)?cite\{([^}]+)\}',body) for k in group.split(','))
assert citations==set(keys)
bbl=(BUILD/'main.bbl').read_text()
assert all(k in bbl for k in keys)

# Check actual final compiler output and inspected page identities.
assert (ROOT/'Appendix_B.pdf').read_bytes()==(BUILD/'main.pdf').read_bytes()
pdf=PdfReader(ROOT/'Appendix_B.pdf')
assert len(pdf.pages)==9
pdf_text='\n'.join(p.extract_text() for p in pdf.pages)
assert '??' not in pdf_text and '\ufffd' not in pdf_text
assert 'Figure B.1' in pdf_text and 'Table B.2' in pdf_text
log=(BUILD/'main.log').read_text()
assert 'Overfull' not in log
assert 'undefined' not in log.replace("Font shape `T1/ccr/b/n' undefined",'')
pages=sorted((ROOT/'working/page_qa_final_revision').glob('page-*.png'))
assert len(pages)==9
validation={
    'Status':'PASS','Revision':'Bounded final thesis revision 2026-10-20',
    'PDFPages':9,'CompiledFromDeliveredLaTeX':True,
    'Compiler':'Tectonic 0.17.0 / XeTeX / BibTeX', 'SourceDateEpoch':1792454400,
    'BodySHA256':sha(ROOT/'appendix_b.tex'),'PDFSHA256':sha(ROOT/'Appendix_B.pdf'),
    'RenderedAndVisuallyInspectedPages':list(range(1,10)),
    'PageRenderSHA256':{p.name:sha(p) for p in pages},
    'NoOverfullBoxes':True,'CitationsAndReferencesResolved':True,
    'ExternalThesisLabelsChecked':sorted(external),'ReferenceEquationNumber':'B.5',
    'ExistingNumericalFieldChecksPassed':268,'NewRegionalDisplayCellsChecked':54,
    'NoNumericalTranscriptionRepairRequired':True,
    'AcceptedNumericalSourcesUnchanged':len(sources),
    'OriginalThesisInputsUnchanged':len(originals),
    'PriorDeliveryPreserved':True,'PreExistingTrackedDiffByteIdentical':True,
    'ExistingSelectedTableCSVsAndWaveformInputsByteIdentical':True,
    'CommonFigureVerticalLimits':[-3,9],'AllFigureCoordinatesPreserved':True,
    'ScientificAnalysisRerun':False,'PhysicalMMCertification':False,
    'NothingStagedCommittedMergedOrPushed':True,'CleanZIPBuild':'PENDING',
}
(ROOT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
header='''APPENDIX B — BOUNDED FINAL REVISION: ACTUAL LATEX BUILD
Date: 2026-10-20. Engine: Tectonic 0.17.0 / XeTeX / BibTeX.
Working directory: appendix_b_delivery/
Successful command (portable executable name):
  SOURCE_DATE_EPOCH=1792454400 TECTONIC_CACHE_DIR=working/tectonic-cache \\
  tectonic -X compile main.tex --only-cached --keep-logs --keep-intermediates \\
  --outdir working/latex-build-final-revision --print
Exit status: 0. Output copied exactly from that build to Appendix_B.pdf.
Nine pages; all rendered and visually inspected, including figure/table pages.

Standalone availability: biblatex uses its supported BibTeX backend because
Biber is absent locally. The XeTeX wrapper keeps Concrete text and uses vector
Computer Modern mathematics. Its pdfLaTeX branch retains the thesis concmath
fonts. The imported body retains the parent thesis fonts and Biber setup.
pdfLaTeX/Overleaf pagination was not executed locally. No fonts/cache shipped.
Initial font-resource fetches were needed for the new footnotes; the recorded
final and clean-extraction builds below use only cached standard TeX resources.

Nonblocking warnings: XeTeX ignores UTF-8 inputenc; biblatex BibTeX compatibility
limitations; Concrete bold b→bx substitution; underfull page-height boxes.
No overfull boxes, unresolved citations/references, clipping or unintended blank
pages remain. First-pass reference warnings in the multipass transcript resolve.
No scientific analysis or statistical resampling was rerun.
'''
(ROOT/'build.log').write_text(header+'\n=== COMPLETE FINAL MULTIPASS TRANSCRIPT ===\n'
    +(ROOT/'working/tectonic_final_revision_compile.log').read_text()
    +'\n=== FINAL TEX LOG ===\n'+log
    +'\n=== BIBTEX LOG ===\n'+(BUILD/'main.blg').read_text())

# The ZIP is a positive list, excluding all local caches, old thesis excerpts,
# raw recordings, prior bundles, bulk outputs and font files.
with zipfile.ZipFile(PRIOR/'Appendix_B_LaTeX_bundle.zip') as z:
    names=set(z.namelist())
names.update('appendix_b_delivery/'+n for n in [
    'tables/paired_regional_results.csv','tables/paired_regional_results.tex',
    'tables/build_regional_table.py','figure_source/FIGURE_B1_VISUAL_QA.json'])
names.update('appendix_b_delivery/'+str(p.relative_to(ROOT)) for p in EVIDENCE.iterdir()
             if p.suffix in {'.md','.json','.csv','.png'})
files=sorted(WORKSPACE/n for n in names)
assert all(p.is_file() for p in files)
assert not any(p.suffix.lower() in {'.ttf','.pfb','.otf','.zip','.abf','.dat','.pxp','.rlt'} for p in files)
archive=ROOT/'Appendix_B_LaTeX_bundle.zip'
def make_zip():
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for p in files:
            z.write(p,p.relative_to(WORKSPACE))
make_zip()
clean=Path(tempfile.mkdtemp(prefix='clean_zip_final_revision_',dir=ROOT/'working'))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    assert all(not Path(n).is_absolute() and '..' not in Path(n).parts for n in z.namelist())
    z.extractall(clean)
project=clean/'appendix_b_delivery'
(project/'build').mkdir()
env=os.environ.copy()
env['TECTONIC_CACHE_DIR']=str(ROOT/'working/tectonic-cache')
env['SOURCE_DATE_EPOCH']='1792454400'
command=[ENGINE,'-X','compile','main.tex','--only-cached','--keep-logs',
         '--keep-intermediates','--outdir','build','--print']
with (ROOT/'working/clean_zip_final_revision_compile.log').open('w') as f:
    subprocess.run(command,cwd=project,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
rebuilt=project/'build/main.pdf'
assert rebuilt.read_bytes()==(ROOT/'Appendix_B.pdf').read_bytes()
validation.update({'CleanZIPBuild':'PASS','CleanZIPPDFByteIdentical':True,
                   'CleanZIPPDFSHA256':sha(rebuilt),'ArchiveFileCount':len(files)})
(ROOT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
with (ROOT/'build.log').open('a') as f:
    f.write('\n=== CLEAN EXTRACTION REBUILD ===\nCRC:PASS; fresh extraction with no auxiliary files.\n')
    f.write('Same engine and SOURCE_DATE_EPOCH; only standard cached TeX resources outside project.\n')
    f.write('Exit status0; nine pages; PDF byte-identical to delivered PDF.\n')
    f.write('PDF SHA256: '+sha(rebuilt)+'\n')
make_zip()  # Only build evidence changes after this check; no LaTeX input changes.
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    assert all(z.read(str(p.relative_to(WORKSPACE)))==p.read_bytes() for p in files)
(ROOT/'working/final_revision_delivery_sha256.json').write_text(json.dumps(
    {str(p.relative_to(ROOT)):sha(p) for p in files},indent=2)+'\n')
print(json.dumps(validation,indent=2))
print('ZIP',archive.stat().st_size,'bytes; SHA256',sha(archive))
