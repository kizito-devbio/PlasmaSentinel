process SIMULATE_READS {

    tag 'long_read_benchmark'

    label 'process_medium'

    input:
    path simulation_reference
    path benchmark_design
    path simulation_config
    path simulator_script

    output:
    path 'simulated/benchmark/*.fastq.gz', emit: benchmark
    path 'simulated/counterfactual/*.fastq.gz', emit: counterfactual
    path 'simulated/simulation_audit', emit: audit

    script:
    """
    python3 "${simulator_script}" \
        --design "${benchmark_design}" \
        --config "${simulation_config}" \
        --reference "${simulation_reference}" \
        --outdir simulated
    """
}
