process BUILD_INDEX {

    tag 'competitive_reference_index'

    label 'process_medium'

    input:
    path detection_reference
    path detector_config

    output:
    path 'detection.mmi', emit: index
    path 'index_build.log', emit: log

    script:
    """
    PRESET=\$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["alignment"]["preset"])' "${detector_config}")

    minimap2 \
        -x "\$PRESET" \
        -t ${task.cpus} \
        -d detection.mmi \
        "${detection_reference}" \
        2> index_build.log

    test -s detection.mmi
    """
}
