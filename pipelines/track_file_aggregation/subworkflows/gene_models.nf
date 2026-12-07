include { VERIFY_SOURCE_CHECKSUM } from '../modules/verify_source_checksum.nf'
include { BIGBED_TO_BED } from '../modules/bigbed_to_bed.nf'
include { MERGE_GENE_MODELS } from '../modules/merge_gene_models.nf'
include { GENE_MODELS_TO_BIGBED } from '../modules/gene_models_to_bigbed.nf'
include { VALIDATE_AGGREGATED_GENE_BIGBED } from '../modules/validate_gene_model_bigbed.nf'
include { CHECKSUM_TRACK } from '../../../modules/track/checksum_track.nf'
include { WRITE_AGGREGATE_RECORD } from '../modules/write_aggregate_record.nf'

workflow AGGREGATE_GENE_MODELS {
    take:
    plan_tsv
    chrom_sizes
    autosql
    aggregator
    record_script

    main:
    source_rows = plan_tsv.splitCsv(header: true, sep: '\t', quote: '"')
        .filter { row -> row.track_type == 'gene_model' }
        .map { row ->
            def meta = [
                id: row.source_entity_id,
                report_id: java.util.UUID.nameUUIDFromBytes("${row.gca_accession}\t${row.aggregate_id}\t${row.source_entity_id}\t${row.track_type}".getBytes('UTF-8')).toString(),
                safe_source_id: row.source_entity_id.replaceAll(/[^A-Za-z0-9_.-]/, '_'),
                source_entity_id: row.source_entity_id,
                source_entity_type: row.source_entity_type,
                gca_accession: row.gca_accession,
                assembly_release: row.assembly_release,
                aggregate_id: row.aggregate_id,
                aggregate_type: row.aggregate_type,
                aggregate_label: row.aggregate_label,
                safe_id: row.aggregate_id.replaceAll(/[^A-Za-z0-9_.-]/, '_'),
                track_type: row.track_type,
                expected_sha256: row.expected_sha256,
                normalization_parameters: 'not_applicable',
                normalization_signature: 'not_applicable',
                aggregation_method: row.aggregation_method,
                metadata_json: java.net.URLDecoder.decode(row.metadata_json, 'UTF-8'),
                source_path: row.source_path,
            ]
            tuple(meta, file(row.track_path, checkIfExists: true))
        }
    checked = VERIFY_SOURCE_CHECKSUM(source_rows)
    source_beds = BIGBED_TO_BED(checked.checked)
    grouped = source_beds.bed
        .map { meta, bed -> tuple("${meta.gca_accession}\\t${meta.aggregate_id}", meta, bed) }
        .groupTuple()
        .map { _key, metas, beds ->
            def first = metas[0]
            def source_ids = metas.collect { item -> item.source_entity_id }.unique().sort()
            def source_paths = metas.collect { item -> item.source_path }.unique().sort()
            def group_meta = first + [
                id: first.aggregate_id,
                report_id: java.util.UUID.nameUUIDFromBytes("${first.gca_accession}\t${first.aggregate_id}\t${first.track_type}".getBytes('UTF-8')).toString(),
                current_track: 'gene_model',
                output_name: "${first.aggregate_id.replaceAll(/[^A-Za-z0-9_.-]/, '_')}.bb",
                source_count: source_ids.size(),
                source_entity_ids: source_ids.join(','),
                source_path: source_paths.join(','),
                normalization_parameters: 'not_applicable',
            ]
            tuple(group_meta, beds)
        }
    merged = MERGE_GENE_MODELS(grouped, aggregator)
    sorted = merged.merged.map { meta, bed -> tuple(meta, bed, chrom_sizes) }
    bigbeds = GENE_MODELS_TO_BIGBED(sorted, autosql)
    validated = VALIDATE_AGGREGATED_GENE_BIGBED(bigbeds.bigbed)
    output_meta = validated.validated.map { meta, track -> tuple(meta + [current_track: 'gene_model'], track) }
    checksummed = CHECKSUM_TRACK(output_meta)
    records = WRITE_AGGREGATE_RECORD(checksummed.checksummed, record_script)

    emit:
    results = records.results
    versions = checked.versions.mix(source_beds.versions).mix(merged.versions)
        .mix(bigbeds.versions).mix(validated.versions).mix(checksummed.versions).mix(records.versions)
}
