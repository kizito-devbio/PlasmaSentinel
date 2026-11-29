#!/usr/bin/env python3

"""Generate deterministic presimulation biological ground truth."""

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "assets"

ORGANISMS = {
    "SAUR": "Staphylococcus aureus",
    "KPNE": "Klebsiella pneumoniae",
    "PAER": "Pseudomonas aeruginosa",
    "SEPI": "Staphylococcus epidermidis",
    "SARG": "Staphylococcus argenteus",
    "KVAR": "Klebsiella variicola",
    "RPIC": "Ralstonia pickettii",
    "HOST_CHR22": "Homo sapiens",
}

TARGETS = {"SAUR", "KPNE", "PAER"}

BACKGROUND = {
    "SEPI": "expected_sepi_reads",
    "SARG": "expected_sarg_reads",
    "KVAR": "expected_kvar_reads",
    "HOST_CHR22": "expected_host_reads",
}


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    design = read_tsv(ASSETS / "benchmark_design.tsv")

    config = json.loads(
        (ASSETS / "simulation_parameters.json").read_text()
    )

    references = read_tsv(
        ASSETS / "reference_manifest.tsv"
    ) + read_tsv(
        ASSETS / "host_reference_manifest.tsv"
    )

    accession_map = {}

    for ref in references:
        if ref["usage"] not in {"simulation", "both"}:
            continue

        code = ref["reference_id"].removesuffix("_SIM")

        accession_map[code] = (
            ref.get("sequence_accession")
            or ref["assembly_accession"]
        )

    rows = []

    for sample in design:
        for code, organism in ORGANISMS.items():

            infection = (
                code in TARGETS
                and code == sample["infection_target"]
            )

            if infection:
                present = True
                role = "infection"
                copies = int(
                    sample["infection_copies_per_ml"]
                )

                expected = (
                    copies
                    * config["plasma_volume_ml"]
                    * config["molecular_recovery_efficiency"]
                    * config[
                        "sequenced_fragments_per_genome_equivalent"
                    ]
                )

            elif code in BACKGROUND:
                expected = int(
                    sample[BACKGROUND[code]]
                )

                present = expected > 0

                role = (
                    "host"
                    if present and code == "HOST_CHR22"
                    else "background"
                    if present
                    else "absent"
                )

                copies = "NA" if present else 0

            else:
                present = False
                role = "absent"
                copies = 0
                expected = 0

            rows.append({
                "sample_id": sample["sample_id"],
                "sample_type": sample["sample_type"],
                "organism_code": code,
                "organism": organism,
                "diagnostic_target": int(code in TARGETS),
                "template_present": int(present),
                "true_infection": int(infection),
                "template_role": role,
                "copies_per_ml": copies,
                "expected_template_reads": expected,
                "source_reference_accession":
                    accession_map[code],
            })

    assert design, "Empty benchmark design"
    sample_ids = [sample["sample_id"] for sample in design]
    assert len(sample_ids) == len(set(sample_ids))
    assert len(rows) == len(design) * len(ORGANISMS)

    targets = [
        row for row in rows
        if row["diagnostic_target"]
    ]

    assert len(targets) == len(design) * len(TARGETS)
    expected_positives = sum(
        sample["infection_target"] != "NONE"
        for sample in design
    )

    positive_labels = sum(r["true_infection"] for r in targets)
    negative_labels = len(targets) - positive_labels

    assert positive_labels == expected_positives

    assert all(
        not r["template_present"]
        for r in rows
        if r["sample_type"] == "blank"
    )

    output = ASSETS / "ground_truth.tsv"

    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    print("Ground truth records:", len(rows))
    print("Diagnostic decisions:", len(targets))
    print("Positive labels:", positive_labels)
    print("Negative labels:", negative_labels)
    print("PASS: Enhanced presimulation ground truth.")


if __name__ == "__main__":
    main()
