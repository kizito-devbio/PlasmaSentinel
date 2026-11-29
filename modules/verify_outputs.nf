process VERIFY_OUTPUTS {

    tag 'benchmark_regression_validation'

    label 'process_low'

    input:
    path simulation_reference
    path detection_reference
    path sequence_manifest
    path ground_truth
    path merged_features
    path predictions
    path metrics
    path error_results
    path expected_checksums
    path verification_script

    output:
    path 'reproducibility_verification.tsv', emit: report

    script:
    """
    mkdir -p \
        references/processed \
        assets \
        results/features \
        results/detection \
        results/evaluation \
        results/error_analysis

    cp -L "${simulation_reference}" references/processed/
    cp -L "${detection_reference}" references/processed/
    cp -L "${sequence_manifest}" references/processed/
    cp -L "${ground_truth}" assets/
    cp -L "${merged_features}" results/features/
    cp -L "${predictions}" results/detection/
    cp -L "${metrics}" results/evaluation/
    cp -L "${error_results}/"* results/error_analysis/

    python3 "${verification_script}" \
        --checksums "${expected_checksums}" \
        --root . \
        --output reproducibility_verification.tsv
    """
}
