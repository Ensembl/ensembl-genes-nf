process BIGBED_TO_BED {
    tag { "${meta.gca_accession}:${meta.aggregate_id}:${meta.source_entity_id}" }
    label 'process_medium'
    container 'https://depot.galaxyproject.org/singularity/ucsc-bigbedtobed:482--h0b57e2e_0'

    input:
    tuple val(meta), path(bigbed)

    output:
    tuple val(meta), path("${meta.safe_source_id}.${meta.track_type}.bed"), emit: bed
    path "${meta.report_id ?: meta.safe_source_id}.bigbed_to_bed.versions.yml", emit: versions

    script:
    """
    bigBedToBed ${bigbed} ${meta.safe_source_id}.${meta.track_type}.bed
    test -s ${meta.safe_source_id}.${meta.track_type}.bed || { echo 'Source BigBed has no rows' >&2; exit 1; }
    printf '"%s":\\n    bigBedToBed: 482\\n' '${task.process}' > ${meta.report_id ?: meta.safe_source_id}.bigbed_to_bed.versions.yml
    """

    stub:
    """
    if [[ '${meta.track_type}' == 'gene_model' ]]; then
        printf 'chr1\\t0\\t1\\ttranscript1\\t0\\t+\\t0\\t1\\t0\\t1\\t1,\\t0,\\tgene1\\tcmpl\\tcmpl\\t0,\\tmRNA\\tgene1\\tgene1\\tprotein_coding\\n' > ${meta.safe_source_id}.${meta.track_type}.bed
    else
        printf 'chr1\\t0\\t100\\tchr1:1-100:+\\t10\\t+\\t10\\t0\\tGT-AG\\n' > ${meta.safe_source_id}.${meta.track_type}.bed
    fi
    printf '"%s":\\n    bigBedToBed: stub\\n' '${task.process}' > ${meta.report_id ?: meta.safe_source_id}.bigbed_to_bed.versions.yml
    """
}
