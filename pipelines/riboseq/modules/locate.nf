process LOCATE {
    tag "${meta.id}"
    label 'process_light'

    input:
    tuple val(meta), val(run)

    output:
    tuple val(meta), path("${run}.collapsed.fa.gz"), emit: collapsed_reads, optional: true
    tuple val(meta), val(run), path("${run}_needs_processing"), emit: needs_processing, optional: true
    path "${run}_input_resolution.tsv", arity: '1', emit: resolution

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # Accept the published STAR input for downstream-only reruns, plus the
    # historical *_rpfs and current *_rpf_20_40 names used by older outputs.
    candidates=(
        "${params.collapsed_read_path}/${run}.collapsed.fa.gz"
        "${params.collapsed_read_path}/${run}_rpf_20_40.collapsed.fa"
        "${params.collapsed_read_path}/${run}_rpf_20_40.collapsed.fa.gz"
        "${params.collapsed_read_path}/${run}_rpfs.collapsed.fa"
        "${params.collapsed_read_path}/${run}_rpfs.collapsed.fa.gz"
        "${params.collapsed_read_path}/${run}_1_rpfs.collapsed.fa.gz"
    )

    found=""
    for candidate in "\${candidates[@]}"; do
        if [ -f "\$candidate" ]; then
            found="\$candidate"
            break
        fi
    done

    if [ -n "\$found" ]; then
        case "\$found" in
            *.gz) ln -s "\$found" "${run}.collapsed.fa.gz" ;;
            *) gzip -c "\$found" > "${run}.collapsed.fa.gz" ;;
        esac
        echo "Found collapsed file for $run: \$found"
        printf 'Run\\tStatus\\tPath\\n' > "${run}_input_resolution.tsv"
        printf '%s\\tFOUND\\t%s\\n' "$run" "\$found" >> "${run}_input_resolution.tsv"
    else
        echo "Collapsed file not found for $run. Needs processing."
        touch "${run}_needs_processing"
        printf 'Run\\tStatus\\tPath\\n' > "${run}_input_resolution.tsv"
        printf '%s\\tNEEDS_PROCESSING\\t\\n' "$run" >> "${run}_input_resolution.tsv"
    fi
    """

    stub:
    def mock_candidates = params.collapsed_read_path ? [
        file("${params.collapsed_read_path}/${run}.collapsed.fa.gz"),
        file("${params.collapsed_read_path}/${run}_rpf_20_40.collapsed.fa"),
        file("${params.collapsed_read_path}/${run}_rpf_20_40.collapsed.fa.gz"),
        file("${params.collapsed_read_path}/${run}_rpfs.collapsed.fa"),
        file("${params.collapsed_read_path}/${run}_rpfs.collapsed.fa.gz"),
        file("${params.collapsed_read_path}/${run}_1_rpfs.collapsed.fa.gz")
    ] : []
    def mock_found = mock_candidates.find { candidate -> candidate.exists() }
    if (mock_found) {
        def mock_link = mock_found.name.endsWith('.gz')
            ? "ln -s '${mock_found}' '${run}.collapsed.fa.gz'"
            : "gzip -c '${mock_found}' > '${run}.collapsed.fa.gz'"
        """
        ${mock_link}
        printf 'Run\\tStatus\\tPath\\n%s\\tFOUND\\t%s\\n' "${run}" '${mock_found}' > "${run}_input_resolution.tsv"
        """
    } else {
        def mock_file = params.fetch ? "${run}_needs_processing" : "${run}.collapsed.fa.gz"
        """
        touch "${mock_file}"
        printf 'Run\\tStatus\\tPath\\n%s\\tSTUB\\t\\n' "${run}" > "${run}_input_resolution.tsv"
        """
    }
}
