import tempfile
import unittest
from pathlib import Path

from docx import Document

from kbuffer_full.pipeline import scan_dataset


class DatasetScanTests(unittest.TestCase):
    def test_six_digit_folders_and_notebook_qc(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "Kabeer full Data"
            animal = root / "Control Experiment" / "ZT3" / "230925"
            animal.mkdir(parents=True)
            (animal / "230925_Experiment.pxp").write_bytes(b"dummy")
            (animal / "slice1_DHC.dat").write_bytes(b"dummy")
            doc = Document()
            doc.add_paragraph("K sensor oscillating during the primary response")
            doc.save(animal / "Notebook_25-Sep-2023.docx")
            # Must be ignored as a non-animal direct child.
            (root / "Control Experiment" / "ZT3" / "231019_Taining").mkdir()
            # Required condition tree may be empty.
            for cond in ["Control Experiment", "Epileptic Experiment"]:
                for zt in ["ZT3", "ZT8", "ZT15"]:
                    (root / cond / zt).mkdir(parents=True, exist_ok=True)

            out = Path(tmp) / "scan"
            inventory, manifest, issues = scan_dataset(root, out)
            self.assertEqual(len(inventory), 1)
            self.assertEqual(str(inventory.iloc[0].DateCode), "230925")
            self.assertEqual(int(inventory.iloc[0].NotebookQCFlagCount), 1)
            self.assertIn("SENSOR_OSCILLATION", inventory.iloc[0].NotebookQCFlags)
            self.assertTrue((out / "notebook_qc_flags.csv").exists())
            self.assertTrue((issues.Issue == "NOTEBOOK_QC_KEYWORD_HIT").any())

    def test_ambiguous_multiple_pxp_is_review(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "Kabeer full Data"
            for cond in ["Control Experiment", "Epileptic Experiment"]:
                for zt in ["ZT3", "ZT8", "ZT15"]:
                    (root / cond / zt).mkdir(parents=True, exist_ok=True)
            animal = root / "Control Experiment" / "ZT8" / "240213"
            animal.mkdir(parents=True)
            (animal / "240213_Experiment.pxp").write_bytes(b"a")
            (animal / "Redo_Experiment_13.pxp").write_bytes(b"b")
            out = Path(tmp) / "scan"
            inventory, _, _ = scan_dataset(root, out)
            self.assertEqual(inventory.iloc[0].PXPSelectionStatus, "AMBIGUOUS_MULTIPLE_PXP")


if __name__ == "__main__":
    unittest.main()
