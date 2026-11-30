"""Import fusion evidence from CIViC."""

import csv
import json
from pathlib import Path

from resolwe.process import (
    FileField,
    IntegerField,
    Persistence,
    Process,
    SchedulingClass,
    StringField,
)

VARIANT_COLUMNS = (
    "feature_type",
    "variant",
    "single_variant_molecular_profile_id",
    "5_prime_partner_status",
    "5_prime_partner",
    "3_prime_partner_status",
    "3_prime_partner",
)

# Keys of an evidence item in the snapshot and the CIViC columns they hold.
EVIDENCE_COLUMNS = {
    "evidence_id": "evidence_id",
    "profile": "molecular_profile",
    "disease": "disease",
    "therapies": "therapies",
    "therapy_interaction_type": "therapy_interaction_type",
    "type": "evidence_type",
    "direction": "evidence_direction",
    "level": "evidence_level",
    "significance": "significance",
    "source_type": "source_type",
    "citation_id": "citation_id",
    "nct_ids": "nct_ids",
}

# CIViC gives the direction "N/A" to evidence of the type Predisposing.
EVIDENCE_DIRECTIONS = ("Supports", "Does Not Support", "N/A")

EVIDENCE_LEVELS = ("A", "B", "C", "D", "E")

CIVIC_LICENSE = "CC0 1.0"


def read_table(path, columns):
    """Return the rows of a tab-separated CIViC file.

    A file without one of the given columns raises ``ValueError``.
    """
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        missing = [column for column in columns if column not in reader.fieldnames]
    if missing:
        raise ValueError(f"The file {Path(path).name} has no column: {missing[0]}.")
    return rows


def fusion_partner(status, symbol):
    """Return the key part of a fusion partner, or ``None`` when it is unknown.

    CIViC gives the status ``known`` to a partner with a gene symbol,
    ``multiple`` to a partner that can be any gene, and ``unknown`` to a
    partner that was not identified. Any gene is written as ``v``.
    """
    if status == "known":
        if not symbol.strip():
            raise ValueError("A CIViC fusion has a known partner without a symbol.")
        return symbol.strip().upper()
    if status == "multiple":
        return "v"
    if status == "unknown":
        return None
    raise ValueError(f"A CIViC fusion has the partner status '{status}'.")


def fusion_key(variant):
    """Return the fusion key of a CIViC variant, or ``None`` to leave it out.

    The key is ``GENE1::GENE2`` with the 5' gene first, upper-case gene
    symbols, and ``v`` for any gene. The following variants are left out:

    - Variants that are not fusions.
    - Fusions with specific exons, e.g. the variant ``e6::e20`` of
      ``EML4::ALK``. Their evidence holds for one breakpoint only.
    - Fusions with an unidentified partner.
    """
    if variant["feature_type"] != "Fusion" or variant["variant"] != "Fusion":
        return None
    five_prime = fusion_partner(
        variant["5_prime_partner_status"], variant["5_prime_partner"]
    )
    three_prime = fusion_partner(
        variant["3_prime_partner_status"], variant["3_prime_partner"]
    )
    if five_prime is None or three_prime is None:
        return None
    return f"{five_prime}::{three_prime}"


def fusion_profiles(variants):
    """Return the fusion key of each molecular profile that is a fusion alone.

    A molecular profile that combines a fusion with another variant, e.g.
    ``KIF5B::RET Fusion AND RET V804L``, is not the profile of a single
    variant, so it is left out.
    """
    profiles = {}
    for variant in variants:
        key = fusion_key(variant)
        profile_id = variant["single_variant_molecular_profile_id"]
        if key is not None and profile_id:
            profiles[profile_id] = key
    return profiles


def evidence_item(row):
    """Return the snapshot evidence item of a CIViC evidence row.

    A row with a value that the annotation cannot use raises ``ValueError``.
    """
    item = {key: row[column] for key, column in EVIDENCE_COLUMNS.items()}
    name = f"The CIViC evidence item {item['evidence_id']}"
    if not item["evidence_id"].isdigit():
        raise ValueError(f"A CIViC evidence item has the ID '{item['evidence_id']}'.")
    if item["direction"] not in EVIDENCE_DIRECTIONS:
        raise ValueError(f"{name} has the direction '{item['direction']}'.")
    if item["level"] not in EVIDENCE_LEVELS:
        raise ValueError(f"{name} has the level '{item['level']}'.")
    if item["source_type"] == "PubMed" and not item["citation_id"].isdigit():
        raise ValueError(f"{name} has the PubMed ID '{item['citation_id']}'.")
    return item


def fusion_evidence(evidence, profiles):
    """Return the evidence items of each fusion, ordered by evidence ID.

    Evidence that is not accepted raises ``ValueError``.
    """
    fusions = {}
    for row in evidence:
        if row["evidence_status"] != "accepted":
            raise ValueError(
                f"The CIViC evidence item {row['evidence_id']} is not accepted. "
                "Use the file AcceptedClinicalEvidenceSummaries.tsv."
            )
        key = profiles.get(row["molecular_profile_id"])
        if key is not None:
            fusions.setdefault(key, []).append(evidence_item(row))
    return {
        key: sorted(fusions[key], key=lambda item: int(item["evidence_id"]))
        for key in sorted(fusions)
    }


def build_snapshot(variants, evidence, release):
    """Return the fusion evidence snapshot of a CIViC release."""
    fusions = fusion_evidence(evidence, fusion_profiles(variants))
    if not fusions:
        raise ValueError("The CIViC files have no evidence for fusions.")
    return {
        "versions": {"civic_release": release, "civic_license": CIVIC_LICENSE},
        "civic": fusions,
    }


class CivicFusions(Process):
    """Import the evidence for gene fusions from a CIViC release.

    [CIViC](https://civicdb.org) is a knowledge base of the clinical
    interpretation of variants in cancer. Its data is in the public domain
    (CC0 1.0). The process takes two files of one CIViC release
    (https://civicdb.org/releases) and keeps the accepted evidence for gene
    fusions, which the ``fusion-annotation`` process adds to detected fusions.

    The evidence is selected by these rules:

    - Only molecular profiles that are a fusion alone are kept. Profiles that
      combine a fusion with other variants or fusions (``AND``, ``OR``,
      ``NOT``) are left out.
    - Only variants that CIViC records as fusions are kept. Gene variants such
      as ``Rearrangement`` name no fusion partners and are left out.
    - The fusion partners are taken from the CIViC variant summaries. A
      partner that can be any gene is written as ``v``, e.g. ``v::RET``.
    - Fusions with specific exons and fusions with an unidentified partner
      are left out.
    - Evidence that is not accepted stops the process.

    The output is a JSON file with two sections. ``versions`` holds the CIViC
    release and license. ``civic`` maps a fusion (``GENE1::GENE2``, 5' gene
    first, upper-case gene symbols) to a list of evidence items with the keys
    ``evidence_id``, ``profile``, ``disease``, ``therapies``,
    ``therapy_interaction_type``, ``type``, ``direction``, ``level``,
    ``significance``, ``source_type``, ``citation_id`` and ``nct_ids``.
    """

    slug = "civic-fusions"
    name = "CIViC fusion evidence"
    process_type = "data:fusionkb:civic"
    version = "1.0.0"
    category = "Import"
    scheduling_class = SchedulingClass.BATCH
    requirements = {
        "expression-engine": "jinja",
        "executor": {
            "docker": {"image": "public.ecr.aws/genialis/resolwebio/common:5.1.0"}
        },
        "resources": {
            "cores": 1,
            "memory": 2048,
            "network": True,
        },
    }
    data_name = 'CIViC fusion evidence ({{ release|default("?") }})'
    persistence = Persistence.RAW

    class Input:
        """Input fields for CivicFusions process."""

        evidence = FileField(
            label="CIViC accepted clinical evidence summaries",
            description="The file AcceptedClinicalEvidenceSummaries.tsv of a "
            "CIViC release.",
        )

        variants = FileField(
            label="CIViC variant summaries",
            description="The file VariantSummaries.tsv of the same CIViC release.",
        )

        release = StringField(
            label="CIViC release",
            description="Name of the CIViC release of both files, " "e.g. 01-Nov-2026.",
        )

    class Output:
        """Output fields for CivicFusions process."""

        snapshot = FileField(label="Fusion evidence")
        release = StringField(label="CIViC release")
        fusions = IntegerField(label="Number of fusions")

    def run(self, inputs, outputs):
        """Build the fusion evidence snapshot."""

        evidence_file = inputs.evidence.import_file(imported_format="extracted")
        variants_file = inputs.variants.import_file(imported_format="extracted")

        try:
            snapshot = build_snapshot(
                variants=read_table(variants_file, VARIANT_COLUMNS),
                evidence=read_table(
                    evidence_file,
                    ("molecular_profile_id", "evidence_status")
                    + tuple(EVIDENCE_COLUMNS.values()),
                ),
                release=inputs.release,
            )
        except ValueError as error:
            self.error(str(error))
            return

        snapshot_file = "civic_fusions.json"
        Path(snapshot_file).write_text(
            json.dumps(snapshot, indent=1, sort_keys=True) + "\n"
        )

        outputs.snapshot = snapshot_file
        outputs.release = inputs.release
        outputs.fusions = len(snapshot["civic"])
