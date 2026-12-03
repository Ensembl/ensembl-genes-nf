process FILTER_PROFILE_ELIGIBLE_BAM {
    tag "${meta.id}"
    label 'process_medium'
    container "${params.getrpf_container ?: 'ghcr.io/jackcurragh/get-rpf@sha256:8717235daa5e232e30cacaa1cae0938c471c0b24ecb1fd6882ed5743898ad76f'}"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*.profile_eligible.bam"), path("*.profile_eligible.bam.bai"), emit: bam_and_bai
    tuple val(meta), path("*.profile_eligibility.json"), emit: stats

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    filter_profile_eligible_bam.py \\
        ${bam} ${prefix}.profile_eligible.bam ${prefix}.profile_eligibility.json
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.profile_eligible.bam
    touch ${prefix}.profile_eligible.bam.bai
    cat > ${prefix}.profile_eligibility.json <<'PROFILE_STATS'
    {"mapped_reads":0,"eligible_reads":0,"eligible_fraction":0.0}
    PROFILE_STATS
    """
}
