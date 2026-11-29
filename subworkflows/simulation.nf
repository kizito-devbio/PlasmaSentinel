include { ACQUIRE_REFERENCES } from '../modules/acquire_references'
include { PREPARE_REFERENCES } from '../modules/prepare_references'
include { GENERATE_GROUND_TRUTH } from '../modules/generate_ground_truth'
include { SIMULATE_READS } from '../modules/simulate_reads'

workflow SIMULATION {

    take:
    reference_selection
    benchmark_design
    simulation_config
    bacterial_checksums
    host_checksum
    scripts

    main:

    ACQUIRE_REFERENCES(
        reference_selection,
        scripts.download_references,
        scripts.download_host,
        bacterial_checksums,
        host_checksum
    )

    PREPARE_REFERENCES(
        ACQUIRE_REFERENCES.out.raw,
        ACQUIRE_REFERENCES.out.bacterial_manifest,
        ACQUIRE_REFERENCES.out.host_manifest,
        scripts.prepare_references
    )

    GENERATE_GROUND_TRUTH(
        benchmark_design,
        simulation_config,
        ACQUIRE_REFERENCES.out.bacterial_manifest,
        ACQUIRE_REFERENCES.out.host_manifest,
        scripts.create_ground_truth
    )

    SIMULATE_READS(
        PREPARE_REFERENCES.out.simulation,
        benchmark_design,
        simulation_config,
        scripts.simulate_reads
    )

    emit:
    simulation_reference = PREPARE_REFERENCES.out.simulation
    detection_reference = PREPARE_REFERENCES.out.detection
    sequence_manifest = PREPARE_REFERENCES.out.manifest
    ground_truth = GENERATE_GROUND_TRUTH.out.truth
    benchmark = SIMULATE_READS.out.benchmark
    counterfactual = SIMULATE_READS.out.counterfactual
    audit = SIMULATE_READS.out.audit
}
