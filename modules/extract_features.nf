process EXTRACT_FEATURES {

    tag "${dataset}:${sample_id}"

    label 'process_low'

    input:
    tuple val(dataset), val(sample_id), path(paf)
    path detector_config
    path sequence_manifest
    path feature_script

    output:
    tuple val(dataset), val(sample_id),
        path("features/${dataset}_${sample_id}.features.tsv"),
        emit: features

    tuple val(dataset), val(sample_id),
        path("features/${dataset}_${sample_id}.read_evidence.tsv"),
        emit: evidence

    tuple val(dataset), val(sample_id),
        path("features/${dataset}_${sample_id}.audit.json"),
        emit: audit

    script:
    """
    python3 "${feature_script}" \
        --paf "${paf}" \
        --dataset "${dataset}" \
        --sample "${sample_id}" \
        --config "${detector_config}" \
        --references "${sequence_manifest}" \
        --outdir features
    """
}
