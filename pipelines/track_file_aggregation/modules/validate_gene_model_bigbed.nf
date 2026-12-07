process VALIDATE_AGGREGATED_GENE_BIGBED {
    tag { "${meta.gca_accession}:${meta.aggregate_id}:gene_model" }
    label 'process_light'
    container 'https://depot.galaxyproject.org/singularity/ucsc-bigbedinfo:482--h0b57e2e_0'

    input:
    tuple val(meta), path(bigbed)

    output:
    tuple val(meta), path(bigbed), emit: validated
    path "${meta.report_id ?: meta.safe_id}.gene_bigbed_validation.versions.yml", emit: versions

    script:
    """
    bigBedInfo ${bigbed} > ${meta.safe_id}.bigBedInfo.txt
    grep -q 'itemCount' ${meta.safe_id}.bigBedInfo.txt || { echo 'Aggregated gene-model BigBed is not readable' >&2; exit 1; }
    grep -q 'fieldCount: 12' ${meta.safe_id}.bigBedInfo.txt || { echo 'Aggregated gene-model BigBed is not BED12' >&2; exit 1; }
    printf '\"%s\":\\n    bigBedInfo: 482\\n' '${task.process}' > ${meta.report_id ?: meta.safe_id}.gene_bigbed_validation.versions.yml
    """

    stub:
    """
    printf '\"%s\":\\n    bigBedInfo: stub\\n' '${task.process}' > ${meta.report_id ?: meta.safe_id}.gene_bigbed_validation.versions.yml
    """
}
