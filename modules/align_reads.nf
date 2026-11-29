process ALIGN_READS {

    tag "${dataset}:${sample_id}"

    label 'process_alignment'

    input:
    tuple val(dataset), val(sample_id), path(fastq)
    path reference_index
    path detector_config

    output:
    tuple val(dataset), val(sample_id),
        path("${dataset}_${sample_id}.paf.gz"),
        emit: alignment

    tuple val(dataset), val(sample_id),
        path("${dataset}_${sample_id}.alignment.log"),
        emit: logs

    script:
    """
    set -euo pipefail

    python3 - "${detector_config}" "${reference_index}" \
        "${fastq}" "${dataset}_${sample_id}" ${task.cpus} <<'PY'
import json
import subprocess
import sys
from pathlib import Path

config_path, index, fastq, prefix, threads = sys.argv[1:]

with open(config_path) as handle:
    config = json.load(handle)["alignment"]

command = [
    "minimap2",
    "-x", config["preset"],
    "-t", threads,
    "-c",
    "--cs=long",
    "--secondary=" + (
        "yes" if config["secondary_alignments"] else "no"
    ),
    "-N", str(config["maximum_secondary_alignments"]),
    "-p", str(config["secondary_score_ratio"]),
    index,
    fastq,
]

temporary = Path(prefix + ".paf.gz.tmp")
destination = Path(prefix + ".paf.gz")

with open(prefix + ".alignment.log", "w") as log:
    with temporary.open("wb") as output:
        aligner = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=log
        )

        compressor = subprocess.Popen(
            ["gzip", "-1", "-n"],
            stdin=aligner.stdout,
            stdout=output,
            stderr=log
        )

        aligner.stdout.close()

        compression_status = compressor.wait()
        alignment_status = aligner.wait()

if alignment_status != 0 or compression_status != 0:
    temporary.unlink(missing_ok=True)
    raise RuntimeError(
        f"Alignment failed: minimap2={alignment_status}, "
        f"gzip={compression_status}"
    )

subprocess.run(["gzip", "-t", str(temporary)], check=True)
temporary.replace(destination)
PY
    """
}
