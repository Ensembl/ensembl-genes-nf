process RUN_PRICE2 {
    tag "${meta.id}:price2"
    label 'process_high'
    errorStrategy { task.attempt <= 3 ? 'retry' : 'ignore' }
    publishDir "${params.outdir}/native_outputs", mode: 'copy', saveAs: { filename -> "price2/${filename}" }
    container 'quay.io/biocontainers/price2:1.2.0--pyhdfd78af_0'

    input:
    tuple val(meta), path(bams), path(bais), path(gtf), path(fasta)

    output:
    tuple val(meta), path('raw'), emit: raw
    path 'versions.yml', emit: versions, topic: versions

    script:
    def processes = params.price2_processes ?: (task.cpus ?: 16)
    def alignEndsType = params.price2_align_ends_type ?: 'endtoend'
    def warmStart = params.price2_warm_start ? 'true' : 'false'
    """
    mkdir -p bam_dir raw
    for bam in ${bams}; do cp "\$bam" bam_dir/; done
    for bai in ${bais}; do cp "\$bai" bam_dir/; done
    python3 - <<'PY'
import json
from pathlib import Path

config = {
    "base_dir": str(Path.cwd()),
    "gtf_path": "${gtf}",
    "fasta_path": "${fasta}",
    "align_ends_type": "${alignEndsType}",
    "processes": int("${processes}"),
    "warm_start": ${warmStart},
}
Path("price2.config.json").write_text(json.dumps(config, indent=2) + "\\n")
PY
    price2 --config price2.config.json
    test -s o_dir/regions_activities/orfs.tsv || { echo 'PRICE2 produced no ORF table' >&2; exit 1; }
    cp -r o_dir raw/
    test -s raw/o_dir/regions_activities/orfs.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        PRICE2: 1.2.0
        align_ends_type: ${alignEndsType}
        processes: ${processes}
    END_VERSIONS
    """

    stub:
    """
    mkdir -p raw/o_dir/regions_activities
    printf 'orf_id\\tgene_id\\ttranscript_id\\tlocus_id\\tgenomic_region\\torf_type\\tRUN1\\n' > raw/o_dir/regions_activities/orfs.tsv
    printf 'ORF1\\tG1\\tTX1\\tL1\\tchr1+:100-220\\tcORF\\t1.0\\n' >> raw/o_dir/regions_activities/orfs.tsv
    printf '"stub":\\n    PRICE2: stub\\n' > versions.yml
    """
}
