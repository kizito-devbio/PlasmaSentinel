include { BUILD_INDEX } from '../modules/build_index'
include { ALIGN_READS } from '../modules/align_reads'
include { EXTRACT_FEATURES } from '../modules/extract_features'
include { MERGE_FEATURES } from '../modules/merge_features'
include { CALL_PATHOGENS } from '../modules/call_pathogens'

workflow DETECTION {

    take:
    detection_reference
    sequence_manifest
    benchmark
    counterfactual
    detector_config
    scripts

    main:

    BUILD_INDEX(
        detection_reference,
        detector_config
    )

    benchmark_reads = benchmark
        .flatten()
        .map { fastq ->
            tuple(
                'benchmark',
                fastq.name.replaceFirst(/\.fastq\.gz$/, ''),
                fastq
            )
        }

    counterfactual_reads = counterfactual
        .flatten()
        .map { fastq ->
            tuple(
                'counterfactual',
                fastq.name.replaceFirst(/\.fastq\.gz$/, ''),
                fastq
            )
        }

    reads = benchmark_reads.mix(counterfactual_reads)

    ALIGN_READS(
        reads,
        BUILD_INDEX.out.index,
        detector_config
    )

    EXTRACT_FEATURES(
        ALIGN_READS.out.alignment,
        detector_config,
        sequence_manifest,
        scripts.extract_features
    )

    feature_tables = EXTRACT_FEATURES.out.features
        .map { dataset, sample_id, table -> table }
        .collect()

    read_evidence = EXTRACT_FEATURES.out.evidence
        .map { dataset, sample_id, evidence -> evidence }
        .collect()

    MERGE_FEATURES(
        feature_tables,
        scripts.merge_features
    )

    CALL_PATHOGENS(
        MERGE_FEATURES.out.features,
        detector_config,
        scripts.call_pathogens
    )

    emit:
    features = MERGE_FEATURES.out.features
    evidence = read_evidence
    predictions = CALL_PATHOGENS.out.calls
    audit = CALL_PATHOGENS.out.audit
}
