process MERGE_GENE_MODELS {
    tag { "${meta.gca_accession}:${meta.aggregate_id}:gene_model" }
    label 'process_medium'
    container 'https://depot.galaxyproject.org/singularity/python:3.11'

    input:
    tuple val(meta), path(source_beds)
    path aggregator

    output:
    tuple val(meta), path("${meta.safe_id}.bigGenePred.bed"), emit: merged
    path "${meta.safe_id}.gene_model_merge.versions.yml", emit: versions

    script:
    """
    python3 ${aggregator} --input ${source_beds.join(' ')} --output ${meta.safe_id}.bigGenePred.bed
    test -s ${meta.safe_id}.bigGenePred.bed || { echo 'Merged gene-model track is empty' >&2; exit 1; }
    printf 'aggregate_id\\tsource_count\\tdeduplication_key\\n${meta.aggregate_id}\\t${meta.source_count}\\tgene_id+transcript_id\\n' > ${meta.safe_id}.gene_model_merge.provenance.tsv
    printf '\"%s\":\\n    aggregate_gene_models: pipeline\\n' '${task.process}' > ${meta.safe_id}.gene_model_merge.versions.yml
    """

    stub:
    """
    printf 'chr1\\t0\\t1\\ttranscript1\\t0\\t+\\t0\\t1\\t0\\t1\\t1,\\t0,\\tgene1\\tcmpl\\tcmpl\\t0,\\tmRNA\\tgene1\\tgene1\\tprotein_coding\\n' > ${meta.safe_id}.bigGenePred.bed
    printf '\"%s\":\\n    aggregate_gene_models: stub\\n' '${task.process}' > ${meta.safe_id}.gene_model_merge.versions.yml
    """
}
