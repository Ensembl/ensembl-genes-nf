process HLA_PRESENTATION {
    label 'process_medium'
    container 'oras://community.wave.seqera.io/library/python:3.12-slim'
    tag "${meta.id}"
    input:
    tuple val(meta), path(peptides)
    path predictions
    output:
    tuple val(meta), path('*.hla_presentation.jsonl'), emit: results
    path 'versions.yml', emit: versions
    script:
    def prefix = task.ext.prefix ?: meta.id
    """
    hla_presentation_axis.py --peptides ${peptides} --predictions ${predictions} \\
        --predictor '${params.hla_predictor}' \\
        --predictor-version '${params.hla_predictor_version}' \\
        --allele-panel '${params.hla_allele_panel}' \\
        --binding-threshold '${params.hla_binding_threshold}' \\
        --output ${prefix}.hla_presentation.jsonl
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        predictor: ${params.hla_predictor} ${params.hla_predictor_version}
    END_VERSIONS
    """
    stub:
    def prefix = task.ext.prefix ?: meta.id
    """
    touch ${prefix}.hla_presentation.jsonl
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.12
        predictor: ${params.hla_predictor} ${params.hla_predictor_version}
    END_VERSIONS
    """
}
