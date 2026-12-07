process MERGE_GENE_MODELS {
    tag { "${meta.gca_accession}:${meta.aggregate_id}:gene_model" }
    label 'process_medium'
    container 'https://depot.galaxyproject.org/singularity/python:3.11'
    publishDir "${params.outdir}", mode: 'copy', overwrite: true, saveAs: { filename ->
        filename.endsWith('.gene_model_merge.provenance.tsv') ?
            "${meta.gca_accession}/${meta.safe_id}/gene_model/${filename}" : null
    }

    input:
    tuple val(meta), path(source_beds)
    path aggregator

    output:
    tuple val(meta), path("${meta.safe_id}.bed12"), emit: merged
    path "${meta.safe_id}.gene_model_merge.provenance.tsv", emit: provenance
    path "${meta.report_id ?: meta.safe_id}.gene_model_merge.versions.yml", emit: versions

    script:
    def source_ids = source_beds.collect { it.name.replaceFirst(/\.gene_model\.bed$/, '') }
    """
    python3 ${aggregator} \\
        --input ${source_beds.join(' ')} \\
        --source-id ${source_ids.join(' ')} \\
        --output ${meta.safe_id}.bed12 \\
        --provenance ${meta.safe_id}.gene_model_merge.provenance.tsv
    test -s ${meta.safe_id}.bed12 || { echo 'Merged gene-model track is empty' >&2; exit 1; }
    test -s ${meta.safe_id}.gene_model_merge.provenance.tsv || { echo 'Gene-model merge provenance is empty' >&2; exit 1; }
    printf '\"%s\":\\n    aggregate_gene_models: pipeline\\n' '${task.process}' > ${meta.report_id ?: meta.safe_id}.gene_model_merge.versions.yml
    """

    stub:
    """
    printf 'chr1\\t0\\t1\\ttranscript1\\t0\\t+\\t0\\t1\\t0\\t1\\t1,\\t0,\\n' > ${meta.safe_id}.bed12
    printf 'source_entity_id\\toriginal_gene_id\\toriginal_transcript_id\\taggregate_gene_id\\taggregate_transcript_id\\tstructure_sha256\\n' > ${meta.safe_id}.gene_model_merge.provenance.tsv
    printf '\"%s\":\\n    aggregate_gene_models: stub\\n' '${task.process}' > ${meta.report_id ?: meta.safe_id}.gene_model_merge.versions.yml
    """
}
