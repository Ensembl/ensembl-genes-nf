process PREPARE_PRICE2_BAMS {
    tag "${meta.id}:price2"
    label 'process_medium'
    errorStrategy { task.attempt <= 3 ? 'retry' : 'ignore' }
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), emit: prepared
    path 'versions.yml', emit: versions, topic: versions

    script:
    def threads = task.cpus ?: 2
    """
    samtools quickcheck ${bam}
    samtools calmd -b -@ ${threads} ${bam} ${fasta} > ${meta.id}.bam
    samtools index -@ ${threads} ${meta.id}.bam
    test -s ${meta.id}.bam && test -s ${meta.id}.bam.bai
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: 1.21
        operation: calmd_for_price2
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.bam ${meta.id}.bam.bai
    printf '"stub":\\n    samtools: stub\\n' > versions.yml
    """
}
