process BIGGENEPRED_TO_BIGBED {
    tag { "${meta.gca_accession}:${meta.id}" }
    label 'process_medium'
    container 'https://depot.galaxyproject.org/singularity/ucsc-bedtobigbed:482--hdc0a859_0'

    input:
    tuple val(meta), path(biggenepred), path(chrom_sizes), path(gtf)
    path autosql

    output:
    tuple val(meta), path("${meta.safe_id}.bb"), path(gtf), emit: bigbed

    script:
    """
    bedToBigBed -type=bed12+8 -as=${autosql} -tab ${biggenepred} ${chrom_sizes} ${meta.safe_id}.bb
    test -s ${meta.safe_id}.bb || { echo 'Gene-model BigBed is empty' >&2; exit 1; }
    """

    stub:
    """
    printf 'stub\\n' > ${meta.safe_id}.bb
    """
}
