process GENE_MODELS_TO_BIGBED {
    tag { "${meta.gca_accession}:${meta.aggregate_id}:gene_model" }
    label 'process_medium'
    container 'https://depot.galaxyproject.org/singularity/ucsc-bedtobigbed:482--hdc0a859_0'

    input:
    tuple val(meta), path(biggenepred), path(chrom_sizes)
    path autosql

    output:
    tuple val(meta), path("${meta.safe_id}.bb"), emit: bigbed
    path "${meta.report_id ?: meta.safe_id}.gene_model_bigbed.versions.yml", emit: versions

    script:
    """
    bedToBigBed -type=bed12+8 -as=${autosql} -tab ${biggenepred} ${chrom_sizes} ${meta.safe_id}.bb
    printf '\"%s\":\\n    bedToBigBed: 482\\n' '${task.process}' > ${meta.report_id ?: meta.safe_id}.gene_model_bigbed.versions.yml
    """

    stub:
    """
    printf 'stub\\n' > ${meta.safe_id}.bb
    printf '\"%s\":\\n    bedToBigBed: stub\\n' '${task.process}' > ${meta.report_id ?: meta.safe_id}.gene_model_bigbed.versions.yml
    """
}
