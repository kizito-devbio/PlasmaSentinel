#!/usr/bin/env python3

"""
Select versioned RefSeq assemblies from the previously
retrieved NCBI candidate manifest.

Selection is explicit, deterministic and independent
of downstream diagnostic performance.
"""

import csv
from pathlib import Path

SOURCE = Path(
    "references/discovery/candidate_assemblies.tsv"
)

OUTPUT = Path("assets/reference_selection.tsv")

SELECTION = [
    ("SAUR_DET", "GCF_057077345.1", "detection"),
    ("SAUR_SIM", "GCF_057127025.1", "simulation"),
    ("KPNE_DET", "GCF_004311565.2", "detection"),
    ("KPNE_SIM", "GCF_061393035.1", "simulation"),
    ("PAER_DET", "GCF_059135445.1", "detection"),
    ("PAER_SIM", "GCF_059737275.1", "simulation"),
    ("SEPI", "GCF_052063235.1", "both"),
    ("SARG", "GCF_000236925.1", "both"),
    ("KVAR", "GCF_988244305.1", "both"),
    ("RPIC", "GCF_016466415.2", "both"),
]

with SOURCE.open() as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    source_fields = reader.fieldnames
    candidates = {
        row["assembly_accession"]: row
        for row in reader
    }

records = []

for reference_id, accession, usage in SELECTION:

    if accession not in candidates:
        raise RuntimeError(
            f"Assembly not found in discovery results: "
            f"{accession}"
        )

    record = {
        "reference_id": reference_id,
        "usage": usage,
        **candidates[accession],
    }

    if not record["biosample_accession"]:
        raise RuntimeError(
            f"Missing BioSample: {accession}"
        )

    records.append(record)

for prefix in ("SAUR", "KPNE", "PAER"):

    detection = next(
        row for row in records
        if row["reference_id"] == prefix + "_DET"
    )

    simulation = next(
        row for row in records
        if row["reference_id"] == prefix + "_SIM"
    )

    assert (
        detection["species_name"]
        == simulation["species_name"]
    )

    assert (
        detection["assembly_accession"]
        != simulation["assembly_accession"]
    )

    assert (
        detection["biosample_accession"]
        != simulation["biosample_accession"]
    )

    print(
        f"PASS: {prefix} simulation/detection "
        "reference separation"
    )

OUTPUT.parent.mkdir(parents=True, exist_ok=True)

with OUTPUT.open("w", newline="") as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=[
            "reference_id",
            "usage",
            *source_fields,
        ],
        delimiter="\t",
    )

    writer.writeheader()
    writer.writerows(records)

print(f"\nSelected assemblies: {len(records)}")
print(f"Manifest: {OUTPUT}")

for row in records:
    print(
        row["reference_id"],
        row["assembly_accession"],
        row["biosample_accession"],
        row["usage"],
        sep=" | ",
    )
