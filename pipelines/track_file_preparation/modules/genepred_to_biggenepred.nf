process GENEPRED_TO_BIGGENEPRED {
    tag { "${meta.gca_accession}:${meta.id}" }
    label 'process_medium'
    container 'https://depot.galaxyproject.org/singularity/ucsc-genepredtobiggenepred:482--h0b57e2e_0'

    input:
    tuple val(meta), path(genepred), path(chrom_sizes), path(gtf)

    output:
    tuple val(meta), path("${meta.safe_id}.bigGenePred.bed"), path(chrom_sizes), path(gtf), emit: biggenepred

    script:
    """
    genePredToBigGenePred ${genepred} ${meta.safe_id}.bigGenePred.bed
    test -s ${meta.safe_id}.bigGenePred.bed || { echo 'bigGenePred conversion produced no records' >&2; exit 1; }
    """

    stub:
    """
    printf 'chr1\\t0\\t1\\ttranscript1\\t0\\t+\\t0\\t1\\t0\\t1\\t1,\\t0,\\tgene1\\tcmpl\\tcmpl\\t0,\\tmRNA\\tgene1\\tgene1\\tprotein_coding\\n' > ${meta.safe_id}.bigGenePred.bed
    """
}
