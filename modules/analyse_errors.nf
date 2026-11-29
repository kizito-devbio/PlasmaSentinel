process ANALYSE_ERRORS {

    tag 'paired_error_attribution'

    label 'process_medium'

    input:
    path simulation_audit
    path simulation_config
    path merged_features
    path read_evidence
    path detector_config
    path evaluation_metrics
    path analysis_script

    output:
    path 'error_analysis', emit: results

    script:
    """
    set -euo pipefail

    mkdir -p features

    cp -L "${merged_features}" features/all_features.tsv

    for evidence in ${read_evidence}; do
        cp -L "\$evidence" features/
    done

    test -s "${evaluation_metrics}"

    python3 "${analysis_script}" \
        --simulation-audit "${simulation_audit}" \
        --simulation-config "${simulation_config}" \
        --features features \
        --config "${detector_config}" \
        --outdir error_analysis
    """
}
