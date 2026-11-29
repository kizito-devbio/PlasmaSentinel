process MERGE_FEATURES {

    tag 'feature_aggregation'

    label 'process_low'

    input:
    path feature_tables
    path merge_script

    output:
    path 'all_features.tsv', emit: features

    script:
    """
    python3 "${merge_script}" \
        --inputs ${feature_tables} \
        --output all_features.tsv
    """
}
