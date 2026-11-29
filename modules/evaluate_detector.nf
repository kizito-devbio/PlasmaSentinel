process EVALUATE_DETECTOR {

    tag 'diagnostic_performance'

    label 'process_low'

    input:
    path ground_truth
    path predictions
    path evaluation_script

    output:
    path 'evaluation', emit: results
    path 'evaluation/performance_metrics.tsv', emit: metrics

    script:
    """
    python3 "${evaluation_script}" \
        --truth "${ground_truth}" \
        --predictions "${predictions}" \
        --outdir evaluation
    """
}
