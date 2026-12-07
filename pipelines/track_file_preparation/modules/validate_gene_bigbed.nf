process VALIDATE_GENE_BIGBED {
    tag { "${meta.gca_accession}:${meta.id}" }
    label 'process_light'
    container 'https://depot.galaxyproject.org/singularity/ucsc-bigbedinfo:482--h0b57e2e_0'

    input:
    tuple val(meta), path(bigbed), path(gtf)

    output:
    tuple val(meta), path(bigbed), path(gtf), emit: validated
    path "${meta.safe_id}.gene_bigbed_validation.tsv", emit: validation

    script:
    """
    bigBedInfo ${bigbed} > ${meta.safe_id}.bigBedInfo.txt
    grep -q 'itemCount' ${meta.safe_id}.bigBedInfo.txt || { echo 'Gene-model BigBed validation failed' >&2; exit 1; }
    grep -q 'fieldCount: 12' ${meta.safe_id}.bigBedInfo.txt || { echo 'Gene-model BigBed is not BED12' >&2; exit 1; }
    printf 'entity_id\\ttrack_type\\tstatus\\n${meta.id}\\tgene_model\\tcomplete\\n' > ${meta.safe_id}.gene_bigbed_validation.tsv
    """

    stub:
    """
    printf 'entity_id\\ttrack_type\\tstatus\\n${meta.id}\\tgene_model\\tcomplete\\n' > ${meta.safe_id}.gene_bigbed_validation.tsv
    """
}
