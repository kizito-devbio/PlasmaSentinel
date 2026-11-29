#!/usr/bin/env python3

"""
Discover complete, latest RefSeq bacterial genome assemblies
using NCBI Entrez E-utilities.

This script discovers candidate assemblies only.
It does not automatically select or download genomes.
"""

import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path
from datetime import datetime, timezone

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

ORGANISMS = {
    "Staphylococcus aureus": "target_pathogen",
    "Klebsiella pneumoniae": "target_pathogen",
    "Pseudomonas aeruginosa": "target_pathogen",
    "Staphylococcus epidermidis": "commensal",
    "Staphylococcus argenteus": "taxonomic_decoy",
    "Klebsiella variicola": "taxonomic_decoy",
    "Ralstonia pickettii": "reagent_contaminant",
}

OUTDIR = Path("references/discovery")
OUTDIR.mkdir(parents=True, exist_ok=True)

FIELDS = [
    "requested_organism",
    "role",
    "assembly_accession",
    "assembly_name",
    "organism",
    "species_name",
    "assembly_status",
    "refseq_category",
    "biosample_accession",
    "bioproject_accession",
    "refseq_ftp_path",
    "assembly_uid",
]


def request_json(endpoint, params):
    params = {
        **params,
        "retmode": "json",
        "tool": "PlasmaSentinel",
    }

    url = BASE + endpoint + "?" + urllib.parse.urlencode(params)

    for attempt in range(1, 4):
        try:
            with urllib.request.urlopen(url, timeout=60) as response:
                result = json.load(response)

            time.sleep(0.4)
            return result

        except Exception as exc:
            print(
                f"Request attempt {attempt} failed: {exc}",
                flush=True,
            )

            if attempt == 3:
                raise

            time.sleep(attempt * 2)


def discover(organism, role):

    query = (
        f'"{organism}"[Organism] '
        'AND "latest refseq"[filter] '
        'AND "complete genome"[filter]'
    )

    search = request_json(
        "esearch.fcgi",
        {
            "db": "assembly",
            "term": query,
            "retmax": 30,
        },
    )

    ids = search["esearchresult"]["idlist"]
    count = search["esearchresult"]["count"]

    print(f"\nOrganism: {organism}")
    print(f"Role: {role}")
    print(f"Matching assemblies: {count}")

    if not ids:
        raise RuntimeError(
            f"No suitable assemblies found for {organism}"
        )

    summary = request_json(
        "esummary.fcgi",
        {
            "db": "assembly",
            "id": ",".join(ids),
        },
    )

    slug = organism.lower().replace(" ", "_")

    raw_record = {
        "query": query,
        "retrieved_utc": datetime.now(
            timezone.utc
        ).isoformat(),
        "search": search,
        "summary": summary,
    }

    with open(
        OUTDIR / f"{slug}.json", "w"
    ) as handle:
        json.dump(raw_record, handle, indent=2)

    result = summary["result"]
    records = []

    for uid in result["uids"]:
        item = result[uid]

        accession = item.get("assemblyaccession", "")
        ftp = item.get("ftppath_refseq", "")
        species = item.get("speciesname", "")

        if not accession.startswith("GCF_"):
            continue

        if not ftp:
            continue

        if species.casefold() != organism.casefold():
            continue

        records.append({
            "requested_organism": organism,
            "role": role,
            "assembly_accession": accession,
            "assembly_name": item.get("assemblyname", ""),
            "organism": item.get("organism", ""),
            "species_name": species,
            "assembly_status": item.get("assemblystatus", ""),
            "refseq_category": item.get("refseq_category", ""),
            "biosample_accession": item.get(
                "biosampleaccn", ""
            ),
            "bioproject_accession": item.get(
                "bioprojectaccn", ""
            ),
            "refseq_ftp_path": ftp,
            "assembly_uid": uid,
        })

    records.sort(
        key=lambda row: (
            row["refseq_category"].lower()
            not in ("reference genome", "representative genome"),
            row["assembly_accession"],
        )
    )

    required = 2 if role == "target_pathogen" else 1

    if len(records) < required:
        raise RuntimeError(
            f"Insufficient validated candidates for {organism}: "
            f"{len(records)} found; {required} required."
        )

    for row in records[:5]:
        print(
            row["assembly_accession"],
            row["assembly_name"],
            row["organism"],
            row["refseq_category"],
            sep=" | ",
        )

    return records


def main():

    all_records = []

    for organism, role in ORGANISMS.items():
        all_records.extend(discover(organism, role))

    output = OUTDIR / "candidate_assemblies.tsv"

    with open(output, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=FIELDS,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(all_records)

    print("\n========== DISCOVERY SUMMARY ==========")
    print(f"Organisms queried: {len(ORGANISMS)}")
    print(f"Validated candidates: {len(all_records)}")
    print(f"Candidate manifest: {output}")
    print(f"Raw NCBI responses: {OUTDIR}")


if __name__ == "__main__":
    main()
