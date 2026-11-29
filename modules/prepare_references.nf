process PREPARE_REFERENCES {

    tag 'reference_databases'

    label 'process_medium'

    input:
    path raw_references
    path bacterial_manifest
    path host_manifest
    path preparation_script

    output:
    path 'references/processed/simulation.fasta', emit: simulation
    path 'references/processed/detection.fasta', emit: detection
    path 'references/processed/sequence_manifest.tsv', emit: manifest
    path 'references/processed/database_summary.json', emit: summary

    script:
    """
    mkdir -p bin assets references/raw references/processed

    cp -L "${preparation_script}" bin/prepare_references.py

    cp -L "${bacterial_manifest}" assets/reference_manifest.tsv
    cp -L "${host_manifest}" assets/host_reference_manifest.tsv

    cp -L "${raw_references}/"* references/raw/

    python3 bin/prepare_references.py
    """
}
