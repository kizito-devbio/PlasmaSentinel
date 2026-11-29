process CALL_PATHOGENS {

    tag 'contamination_aware_inference'

    label 'process_low'

    input:
    path features
    path detector_config
    path caller_script

    output:
    path 'detection/diagnostic_calls.tsv', emit: calls
    path 'detection/detector_audit.json', emit: audit

    script:
    """
    python3 "${caller_script}" \
        --features "${features}" \
        --config "${detector_config}" \
        --outdir detection
    """
}
