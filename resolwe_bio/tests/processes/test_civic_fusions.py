from pathlib import Path

from resolwe.flow.models import Data
from resolwe.test import tag_process

from resolwe_bio.utils.test import BioProcessTestCase


class CivicFusionsProcessorTestCase(BioProcessTestCase):
    @tag_process("civic-fusions")
    def test_civic_fusions(self):
        input_folder = Path("civic_fusions") / "input"
        output_folder = Path("civic_fusions") / "output"

        civic_fusions = self.run_process(
            "civic-fusions",
            {
                "evidence": input_folder / "AcceptedClinicalEvidenceSummaries.tsv.gz",
                "variants": input_folder / "VariantSummaries.tsv.gz",
                "release": "nightly-2026-11-28",
            },
        )

        self.assertFile(civic_fusions, "snapshot", output_folder / "civic_fusions.json")
        self.assertFields(civic_fusions, "release", "nightly-2026-11-28")
        self.assertFields(civic_fusions, "fusions", 4)

        civic_fusions = self.run_process(
            "civic-fusions",
            {
                "evidence": input_folder / "VariantSummaries.tsv.gz",
                "variants": input_folder / "VariantSummaries.tsv.gz",
                "release": "nightly-2026-11-28",
            },
            Data.STATUS_ERROR,
        )

        self.assertEqual(
            civic_fusions.process_error,
            ["The file VariantSummaries.tsv has no column: molecular_profile_id."],
        )
