process CHECK_CLEANLINESS {
    tag "${meta.id}"
    label 'process_medium'

    conda "conda-forge::python=3.10 conda-forge::biopython"
    container "ghcr.io/jackcurragh/get-rpf@sha256:8717235daa5e232e30cacaa1cae0938c471c0b24ecb1fd6882ed5743898ad76f"

    input:
    tuple val(meta), path(input_file)
    val count_pattern

    output:
    tuple val(meta), path("*_report.txt"), emit: report
    tuple val(meta), path("*rpf_checks.txt"), emit: rpf_checks
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    getRPF check-cleanliness ${input_file} \\
        --format collapsed \\
        --output . \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        getRPF: \$(getRPF --version 2>&1 | sed 's/getRPF version //g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_report.txt
    touch ${prefix}_rpf_checks.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        getRPF: 0.5.0
    END_VERSIONS
    """
}
