process GENERATE_FIGURE {

    tag 'benchmark_visualisation'

    label 'process_low'

    input:
    path metrics
    path error_results
    path figure_script

    output:
    path 'figures', emit: figures

    script:
    """
    python3 "${figure_script}" \
        --metrics "${metrics}" \
        --failure-analysis "${error_results}/infection_failure_analysis.tsv" \
        --outdir figures
    """
}
