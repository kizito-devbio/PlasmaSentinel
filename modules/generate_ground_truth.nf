process GENERATE_GROUND_TRUTH {

    tag 'presimulation_design'

    label 'process_low'

    input:
    path benchmark_design
    path simulation_config
    path bacterial_manifest
    path host_manifest
    path truth_script

    output:
    path 'assets/ground_truth.tsv', emit: truth

    script:
    """
    mkdir -p bin assets

    cp -L "${truth_script}" bin/create_ground_truth.py

    cp -L "${benchmark_design}" assets/benchmark_design.tsv
    cp -L "${simulation_config}" assets/simulation_parameters.json
    cp -L "${bacterial_manifest}" assets/reference_manifest.tsv
    cp -L "${host_manifest}" assets/host_reference_manifest.tsv

    python3 bin/create_ground_truth.py
    """
}
