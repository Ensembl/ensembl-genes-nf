process BIGWIG_TO_FIGWIG {
    tag "${meta.id}"
    label 'process_medium'

    // FigWig is a PyPI package rather than a UCSC binary.  The pip package
    // keeps conda-profile execution reproducible; the guarded install also
    // supports the existing local/container profiles when FigWig is absent.
    conda "conda-forge::python=3.11 pip::figwig=0.3.2"

    input:
    tuple val(meta), val(track_metas), path(bigwigs)
    path chrom_sizes

    output:
    tuple val(meta), path("*.fw"), emit: figwig
    tuple val(meta), path("*.figwig.tsv"), emit: metadata
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def bw_files = bigwigs instanceof List ? bigwigs : [bigwigs]
    def metadata_rows = track_metas instanceof List ? track_metas : [track_metas]
    if (bw_files.size() != metadata_rows.size()) {
        error "BIGWIG_TO_FIGWIG received ${bw_files.size()} BigWigs but ${metadata_rows.size()} metadata records for ${meta.id}"
    }

    def metadata_name = "${meta.id}.figwig.tsv"
    def output_name = "${meta.id}.fw"
    def header = "file\tname\trun\tstrand\tread_length\tbam_type\ttrack_tier\tribometric_json\tribometric_html"
    def rows = bw_files.withIndex().collect { bw, index ->
        def source_meta = metadata_rows[index] ?: [:]
        def match = (bw.name =~ /\.(forward|reverse)\.rl([0-9]+)\.bw$/)
        if (!match.find()) {
            error "Cannot infer strand/read length from granular BigWig: ${bw.name}"
        }
        def strand = match.group(1)
        def read_length = match.group(2)
        def run = (source_meta.run ?: source_meta.id ?: 'unknown').toString()
        def bam_type = (source_meta.bam_type ?: 'unknown').toString()
        def track_tier = (source_meta.track_tier ?: 'unknown').toString()
        def safe = { value -> value.replaceAll(/[^A-Za-z0-9_.-]+/, '_') }
        def track_name = [run, bam_type, track_tier, strand, "rl${read_length}"].collect(safe).join('.')
        def ribometric_json = "${run}_RiboMetric.json"
        def ribometric_html = "${run}_RiboMetric.html"
        [bw.name, track_name, run, strand, read_length, bam_type, track_tier, ribometric_json, ribometric_html]
            .collect { it.toString() }
            .join('\t')
    }
    def bw_args = bw_files.collect { "'${it.name}'" }.join(' ')
    def genome_arg = params.genome_assembly ? "-g '${params.genome_assembly}'" : ''
    def figwig_pip_spec = params.figwig_pip_spec ?: 'figwig==0.3.2'
    // Keep the here-document delimiter at column zero in the generated shell
    // script.  A quoted delimiter does not accept leading spaces, and Nextflow
    // preserves the indentation on this interpolated block.
    """
cat > ${metadata_name} <<'EOF_METADATA'
${header}
${rows.join('\n')}
EOF_METADATA

    if ! command -v figwig >/dev/null 2>&1; then
        python -m pip install -q --no-cache-dir '${figwig_pip_spec}'
    fi

    figwig bw2fw \\
        -o '${output_name}' \\
        -m '${metadata_name}' \\
        -s '${chrom_sizes}' \\
        ${genome_arg} \\
        -p ${task.cpus} \\
        ${bw_args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        figwig: \$(figwig --version | sed 's/^figwig //')
    END_VERSIONS
    """

    stub:
    def metadata_name = "${meta.id}.figwig.tsv"
    def output_name = "${meta.id}.fw"
    """
    touch ${output_name}
    cat <<-END_METADATA > ${metadata_name}
    file\tname\trun\tstrand\tread_length\tbam_type\ttrack_tier\tribometric_json\tribometric_html
    stub\tstub\t${meta.id}\tforward\t28\t${meta.bam_type ?: 'unknown'}\t${meta.track_tier ?: 'unknown'}\t${meta.id}_RiboMetric.json\t${meta.id}_RiboMetric.html
    END_METADATA
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        figwig: 0.3.2
    END_VERSIONS
    """
}
