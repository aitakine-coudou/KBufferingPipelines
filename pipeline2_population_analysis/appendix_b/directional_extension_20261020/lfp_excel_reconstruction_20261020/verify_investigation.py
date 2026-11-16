"""Verify the bounded evidence and preservation contracts without rerunning analysis."""
from pathlib import Path
import hashlib
import json
import subprocess

RUN=Path(__file__).resolve().parent
DELIVERY=RUN.parents[1]
WORKSPACE=DELIVERY.parent

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()

def read(relative):
    return json.loads((RUN/relative).read_text())

def main():
    start=read('ROOT_AUDIT_START.json')
    for name,expected in start['ProtectedPreviousDeliveryFiles'].items():
        assert sha(DELIVERY/name)==expected,name
    for name,expected in start['InputWorkbookSHA256'].items():
        assert sha(WORKSPACE/name)==expected,name
    originals=read('pxp_audit/ORIGINAL_INPUT_MANIFEST.json')
    for record in originals:
        assert sha(WORKSPACE/record['PXP'])==record['PXP_SHA256']==record['PriorR6PXP_SHA256']
        assert sha(WORKSPACE/record['History'])==record['HistorySHA256']
    assert subprocess.check_output(['git','diff','--binary'],cwd=WORKSPACE)==(RUN/'git_diff_start.patch').read_bytes()
    assert not subprocess.check_output(['git','diff','--cached','--name-only'],cwd=WORKSPACE)
    subprocess.run(['git','diff','--check'],cwd=WORKSPACE,check=True)
    branch=subprocess.check_output(['git','branch','--show-current'],cwd=WORKSPACE,text=True).strip()
    head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=WORKSPACE,text=True).strip()
    assert branch==start['Branch'] and head==start['HEAD']
    for args,name in [(['status','--short'],'git_status_final.txt'),(['diff','--stat'],'git_diff_final_stat.txt')]:
        (RUN/name).write_bytes(subprocess.check_output(['git',*args],cwd=WORKSPACE))
    totals=read('workbook_audit/excel_pxp_integral_sum_comparison.json')
    independent=read('independent_review/independent_32_integral_checks.json')
    single=read('single_pulse_audit/single_pulse_validation.json')
    independent_single=read('independent_review/independent_single_pulse_checks.json')
    replay=read('pxp_audit/preserved_working_state_replay_checks.json')
    independent_replay=read('independent_review/independent_conditional_working_replay_checks.json')
    contracts=read('independent_review/identifiability_contracts.json')
    assert totals['FullIntegralRoundingMatches']==32 and totals['PSPOnlyRoundingMatches']==0
    assert totals['ExactProtocolLabelFullComparisons']==24 and totals['Disputed2p5HzDurationComparisons']==8
    assert independent['Passed'] and independent['FullNumericalRoundingMatches']==32
    assert single['PSPSPMeasurementsChecked']==single['MatchesOriginalExcelAndRecordedHistory']==16
    assert independent_single['Passed'] and independent_single['SameStoredArrayAdmitsMultipleRecordedBoundChoicesWithIdenticalExtremum']==16
    assert len(replay)==2 and all(not r['StrictNumericalFullPass'] and not r['ExactFloat32FullEquality'] for r in replay)
    assert independent_replay['StrictFailuresPreserved']==2 and independent_replay['NumericalValidationPassed']
    assert contracts['Passed'] and contracts['TestsRun']==4
    result=dict(Status='BOUNDED_INVESTIGATION_COMPLETE_WITH_UNRESOLVED_PROCESSING_RULES',
        BiologicalAnimalsDirectlyChecked=2,OriginalWorkbookPathsUnchanged=11,DistinctOriginalWorkbooks=7,
        OriginalPXPFilesUnchangedAndMatchingR6=2,ProtectedPreviousDeliveryFilesUnchanged=len(start['ProtectedPreviousDeliveryFiles']),
        HistoricalAmplitudeMatches=16,HistoricalIntegralNumericalMatches=32,
        ExactProtocolLabelIntegralMatches=24,QualifiedDurationLabelIntegralMatches=8,PSPOnlyIntegralMatches=0,
        IndependentNumericalChecksPassed=True,SyntheticIdentifiabilityContractsPassed=4,
        ConditionalWorkingStateExactReplayFailuresPreserved=2,
        All45AnimalsLFPValidationPerformed=False,NeuronalCovariateAdmission=False,
        PhysicalGainCertification=False,NewPopulationStatistics=False,PotassiumRecalibration=False,
        DATOrABFExtraction=False,TargetedOriginalPXPReading=True,
        PreExistingTrackedDiffByteIdentical=True,GitDiffCheckClean=True,NothingStaged=True,
        Branch=branch,HEAD=head,NoCommitMergeOrPush=True,ScriptSHA256=sha(__file__))
    (RUN/'INVESTIGATION_VALIDATION.json').write_text(json.dumps(result,indent=2)+'\n')
    names=[p for p in sorted(RUN.rglob('*')) if p.is_file() and '__pycache__' not in p.parts and p.name!='INVESTIGATION_FILE_SHA256.json']
    (RUN/'INVESTIGATION_FILE_SHA256.json').write_text(json.dumps({str(p.relative_to(RUN)):sha(p) for p in names},indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
