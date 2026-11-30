from django.test import SimpleTestCase

from resolwe_bio.processes.import_data.civic_fusions import (
    build_snapshot,
    fusion_evidence,
    fusion_key,
    fusion_profiles,
)


def variant(five_prime, three_prime, profile_id="", **fields):
    row = {
        "feature_type": "Fusion",
        "variant": "Fusion",
        "single_variant_molecular_profile_id": profile_id,
        "5_prime_partner_status": "known" if five_prime else "multiple",
        "5_prime_partner": five_prime,
        "3_prime_partner_status": "known" if three_prime else "multiple",
        "3_prime_partner": three_prime,
    }
    row.update(fields)
    return row


def evidence(evidence_id, profile_id, **fields):
    row = {
        "evidence_id": evidence_id,
        "molecular_profile_id": profile_id,
        "molecular_profile": "KIF5B::RET Fusion",
        "disease": "Lung Adenocarcinoma",
        "therapies": "Vandetanib",
        "therapy_interaction_type": "",
        "evidence_type": "Predictive",
        "evidence_direction": "Supports",
        "evidence_level": "C",
        "significance": "Sensitivity/Response",
        "source_type": "PubMed",
        "citation_id": "23584301",
        "nct_ids": "",
        "evidence_status": "accepted",
        "evidence_statement": "A statement that the snapshot does not keep.",
    }
    row.update(fields)
    return row


class CivicFusionsTestCase(SimpleTestCase):
    def test_fusion_key_takes_the_partners_from_the_partner_columns(self):
        cases = [
            (variant("KIF5B", "RET"), "KIF5B::RET"),
            (variant("C2orf44", "ALK"), "C2ORF44::ALK"),
            (variant("", "RET"), "v::RET"),
            (variant("KMT2A", ""), "KMT2A::v"),
        ]
        for row, key in cases:
            with self.subTest(key=key):
                self.assertEqual(fusion_key(row), key)

    def test_variants_that_are_not_plain_fusions_have_no_fusion_key(self):
        cases = {
            "gene variant": variant("", "", feature_type="Gene", variant="V600E"),
            "specific exons": variant("EML4", "ALK", variant="e6::e20"),
            "unidentified partner": variant(
                "FGFR2", "", **{"3_prime_partner_status": "unknown"}
            ),
        }
        for name, row in cases.items():
            with self.subTest(name=name):
                self.assertIsNone(fusion_key(row))

    def test_unexpected_partner_status_fails(self):
        row = variant("KIF5B", "RET", **{"5_prime_partner_status": "novel"})

        with self.assertRaisesMessage(ValueError, "partner status 'novel'"):
            fusion_key(row)

    def test_known_partner_without_symbol_fails(self):
        row = variant("", "RET", **{"5_prime_partner_status": "known"})

        with self.assertRaisesMessage(ValueError, "known partner without a symbol"):
            fusion_key(row)

    def test_fusion_profiles_keep_only_profiles_of_a_single_fusion(self):
        variants = [
            variant("KIF5B", "RET", "269"),
            variant("", "RET", "1595"),
            # A variant that only occurs in profiles with other variants.
            variant("EGFR", "SEPTIN14", ""),
            variant("EML4", "ALK", "499", variant="e6::e20"),
            variant("", "", "12", feature_type="Gene", variant="V600E"),
        ]

        self.assertEqual(
            fusion_profiles(variants), {"269": "KIF5B::RET", "1595": "v::RET"}
        )

    def test_evidence_is_grouped_by_fusion_and_ordered_by_evidence_id(self):
        profiles = {"269": "KIF5B::RET", "1595": "v::RET"}
        rows = [
            evidence("1622", "269"),
            evidence("7066", "1595", molecular_profile="v::RET Fusion"),
            evidence("698", "269"),
            # Evidence of a profile that combines a fusion with a variant.
            evidence("9000", "5216"),
        ]

        fusions = fusion_evidence(rows, profiles)

        self.assertEqual(list(fusions), ["KIF5B::RET", "v::RET"])
        self.assertEqual(
            [item["evidence_id"] for item in fusions["KIF5B::RET"]], ["698", "1622"]
        )
        self.assertEqual(
            fusions["v::RET"][0],
            {
                "evidence_id": "7066",
                "profile": "v::RET Fusion",
                "disease": "Lung Adenocarcinoma",
                "therapies": "Vandetanib",
                "therapy_interaction_type": "",
                "type": "Predictive",
                "direction": "Supports",
                "level": "C",
                "significance": "Sensitivity/Response",
                "source_type": "PubMed",
                "citation_id": "23584301",
                "nct_ids": "",
            },
        )

    def test_evidence_that_is_not_accepted_fails(self):
        rows = [evidence("698", "12", evidence_status="submitted")]

        with self.assertRaisesMessage(ValueError, "698 is not accepted"):
            fusion_evidence(rows, {"269": "KIF5B::RET"})

    def test_fusion_evidence_with_unusable_values_fails(self):
        cases = {
            "has the ID 'EID698'": {"evidence_id": "EID698"},
            "has the direction 'Maybe'": {"evidence_direction": "Maybe"},
            "has the level 'F'": {"evidence_level": "F"},
            "has the PubMed ID ''": {"citation_id": ""},
        }
        for message, fields in cases.items():
            with self.subTest(message=message):
                rows = [{**evidence("698", "269"), **fields}]

                with self.assertRaisesMessage(ValueError, message):
                    fusion_evidence(rows, {"269": "KIF5B::RET"})

    def test_evidence_without_a_direction_is_kept(self):
        rows = [evidence("698", "269", evidence_direction="N/A")]

        fusions = fusion_evidence(rows, {"269": "KIF5B::RET"})

        self.assertEqual(fusions["KIF5B::RET"][0]["direction"], "N/A")

    def test_citation_of_another_source_type_need_not_be_a_number(self):
        rows = [evidence("698", "269", source_type="ASCO", citation_id="")]

        fusions = fusion_evidence(rows, {"269": "KIF5B::RET"})

        self.assertEqual(fusions["KIF5B::RET"][0]["source_type"], "ASCO")

    def test_snapshot_records_the_release_and_the_license(self):
        snapshot = build_snapshot(
            [variant("KIF5B", "RET", "269")], [evidence("698", "269")], "01-Nov-2026"
        )

        self.assertEqual(
            snapshot["versions"],
            {"civic_release": "01-Nov-2026", "civic_license": "CC0 1.0"},
        )
        self.assertEqual(list(snapshot["civic"]), ["KIF5B::RET"])

    def test_snapshot_without_fusion_evidence_fails(self):
        with self.assertRaisesMessage(ValueError, "no evidence for fusions"):
            build_snapshot([variant("KIF5B", "RET", "269")], [], "01-Nov-2026")
