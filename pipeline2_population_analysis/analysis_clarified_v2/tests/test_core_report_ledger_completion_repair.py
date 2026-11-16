import importlib.util
from pathlib import Path
import sys
import unittest
import pandas as pd

S=Path(__file__).resolve().parents[1]/'scripts';sys.path.insert(0,str(S))
spec=importlib.util.spec_from_file_location('complete_ledger',S/'complete_core_report_ledgers_repair.py');p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)


class LedgerRootCauses(unittest.TestCase):
    def test_empty_reference_because_load_support_is_not_metric_qc(self):
        self.assertEqual(p.root_category({'Epileptic|DH|REFERENCE_LOAD_OUTSIDE_TRAINING_SUPPORT':5}), 'REFERENCE_LOAD_OUT_OF_SUPPORT')
        self.assertEqual(p.root_category({'Vulnerability:NOT_ESTIMABLE_FEWER_THAN_3_PROTOCOLS':4}), 'INSUFFICIENT_VALID_PROTOCOLS')

    def test_group_reference_context_preserves_condition_region_protocol(self):
        d=pd.DataFrame([dict(Domain='HistoricalAppliedK',ZT=3,Condition=c,Region=r,ProtocolID=protocol,
          ReferenceStatus='REFERENCE_LOAD_OUTSIDE_TRAINING_SUPPORT') for c in ['Control','Epileptic'] for r in ['DH','VH'] for protocol in ['10Hz_10s','10Hz_30s']])
        row=pd.Series(dict(Domain='HistoricalAppliedK',ZT=3,Metric='PrimaryResilienceResidual',Condition='Epileptic-Control_DH'))
        counts=p.source_context(d,pd.DataFrame(),row)
        self.assertEqual(sum(counts.values()),2);self.assertTrue(all('|DH|' in k for k in counts))


if __name__=='__main__':unittest.main()
