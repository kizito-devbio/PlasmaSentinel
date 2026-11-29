process ACQUIRE_REFERENCES {

    tag 'versioned_refseq_download'

    label 'process_medium'

    input:
    path reference_selection
    path bacterial_downloader
    path host_downloader
    path bacterial_checksums
    path host_content_checksum

    output:
    path 'references/raw', emit: raw
    path 'assets/reference_manifest.tsv', emit: bacterial_manifest
    path 'assets/host_reference_manifest.tsv', emit: host_manifest
    path 'reference_verification.log', emit: verification

    script:
    """
    set -euo pipefail

    mkdir -p bin assets references/raw

    cp -L "${reference_selection}" assets/reference_selection.tsv
    cp -L "${bacterial_downloader}" bin/download_references.py
    cp -L "${host_downloader}" bin/download_host.py

    python3 bin/download_references.py
    python3 bin/download_host.py

    sha256sum -c "${bacterial_checksums}" \
        | tee reference_verification.log

    EXPECTED=\$(cat "${host_content_checksum}")

    OBSERVED=\$(gzip -dc references/raw/NC_000022.11_host.fna.gz \
        | sha256sum | awk '{print \$1}')

    if [[ "\$EXPECTED" != "\$OBSERVED" ]]; then
        echo "ERROR: Human reference content checksum mismatch" >&2
        exit 1
    fi

    echo "Human reference content checksum: PASS" \
        | tee -a reference_verification.log
    """
}
