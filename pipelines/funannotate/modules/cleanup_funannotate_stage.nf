def shell_quote(value: String) {
    "'${value.replace("'", "'\\''")}'"
}

process CLEANUP_FUNANNOTATE_STAGE {
    tag "${meta.assembly_accession}:${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/curl:7.80.0@sha256:a7e3e10f5b162ac7fdf7fd582056037883e8019611d75a138a7808412161e225'
    containerOptions '--bind /etc:/etc'

    input:
    tuple val(meta), path(funannotate_results)
    val stage_dir

    output:
    path 'cleanup_report.txt', emit: report

    script:
    def target = "${stage_dir}/${meta.safe_id}"
    """
    if [ -d ${shell_quote(target)} ]; then
        find ${shell_quote(target)} -mindepth 1 -maxdepth 1 -exec rm -rf -- {} +
        rmdir ${shell_quote(target)} 2>/dev/null || true
        status='removed'
    else
        status='already_absent'
    fi
    printf '%s\\t%s\\n' ${shell_quote(meta.assembly_accession)} "\$status" > cleanup_report.txt
    """

    stub:
    """
    printf '%s\\tstub\\n' '${meta.assembly_accession}' > cleanup_report.txt
    """
}
