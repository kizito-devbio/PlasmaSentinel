nextflow.enable.dsl = 2

include { SIMULATION } from './subworkflows/simulation'
include { DETECTION } from './subworkflows/detection'
include { EVALUATION } from './subworkflows/evaluation'
include { VERIFY_OUTPUTS } from './modules/verify_outputs'

workflow {

    scripts = [
        download_references: file("${projectDir}/bin/download_references.py", checkIfExists: true),
        download_host: file("${projectDir}/bin/download_host.py", checkIfExists: true),
        prepare_references: file("${projectDir}/bin/prepare_references.py", checkIfExists: true),
        create_ground_truth: file("${projectDir}/bin/create_ground_truth.py", checkIfExists: true),
        simulate_reads: file("${projectDir}/bin/simulate_reads.py", checkIfExists: true),
        extract_features: file("${projectDir}/bin/extract_features.py", checkIfExists: true),
        merge_features: file("${projectDir}/bin/merge_features.py", checkIfExists: true),
        call_pathogens: file("${projectDir}/bin/call_pathogens.py", checkIfExists: true),
        evaluate_detector: file("${projectDir}/bin/evaluate_detector.py", checkIfExists: true),
        analyse_errors: file("${projectDir}/bin/analyse_errors.py", checkIfExists: true),
        generate_figure: file("${projectDir}/bin/generate_figure.py", checkIfExists: true),
        verify_outputs: file("${projectDir}/bin/verify_outputs.py", checkIfExists: true)
    ]

    reference_selection = file(params.reference_selection, checkIfExists: true)
    benchmark_design = file(params.benchmark_design, checkIfExists: true)
    simulation_config = file(params.simulation_config, checkIfExists: true)
    detector_config = file(params.detector_config, checkIfExists: true)
    bacterial_checksums = file(params.bacterial_checksums, checkIfExists: true)
    host_checksum = file(params.host_checksum, checkIfExists: true)

    SIMULATION(
        reference_selection,
        benchmark_design,
        simulation_config,
        bacterial_checksums,
        host_checksum,
        scripts
    )

    DETECTION(
        SIMULATION.out.detection_reference,
        SIMULATION.out.sequence_manifest,
        SIMULATION.out.benchmark,
        SIMULATION.out.counterfactual,
        detector_config,
        scripts
    )

    EVALUATION(
        SIMULATION.out.ground_truth,
        DETECTION.out.predictions,
        SIMULATION.out.audit,
        simulation_config,
        DETECTION.out.features,
        DETECTION.out.evidence,
        detector_config,
        scripts
    )

    if (params.verify.toString().toBoolean()) {

        VERIFY_OUTPUTS(
            SIMULATION.out.simulation_reference,
            SIMULATION.out.detection_reference,
            SIMULATION.out.sequence_manifest,
            SIMULATION.out.ground_truth,
            DETECTION.out.features,
            DETECTION.out.predictions,
            EVALUATION.out.metrics,
            EVALUATION.out.errors,
            file(params.expected_checksums, checkIfExists: true),
            scripts.verify_outputs
        )
    }
}
