include { VALIDATE_GTF } from '../modules/gtf_validation.nf'
include { GTF_TO_GENEPRED } from '../modules/gtf_to_genepred.nf'
include { GENEPRED_TO_BIGGENEPRED } from '../modules/genepred_to_biggenepred.nf'
include { SORT_GENE_MODELS } from '../modules/sort_bed12.nf'
include { BIGGENEPRED_TO_BIGBED } from '../modules/biggenepred_to_bigbed.nf'
include { VALIDATE_GENE_BIGBED } from '../modules/validate_gene_bigbed.nf'
include { SCALLOP } from '../modules/scallop.nf'
include { CHECKSUM_TRACK } from '../../../modules/track/checksum_track.nf'
include { WRITE_TRACK_RECORD } from '../modules/write_track_record.nf'

workflow PREPARE_GENE_MODEL_TRACKS {
    take:
    gene_entities // tuple [meta, gtf, chrom_sizes]

    main:
    checked = VALIDATE_GTF(gene_entities, file("${projectDir}/bin/validate_gtf.py"))
    genepred = GTF_TO_GENEPRED(checked.validated)
    biggenepred = GENEPRED_TO_BIGGENEPRED(genepred.genepred)
    sorted = SORT_GENE_MODELS(biggenepred.biggenepred)
    bigbed = BIGGENEPRED_TO_BIGBED(
        sorted.sorted,
        file("${projectDir}/resources/bigGenePred.as", checkIfExists: true),
    )
    validated = VALIDATE_GENE_BIGBED(bigbed.bigbed)
    record_input = validated.validated.map { meta, track, source ->
        tuple(meta + [current_track: 'gene_model', source_path: source.toString()], track)
    }
    checksummed = CHECKSUM_TRACK(record_input)
    records = WRITE_TRACK_RECORD(checksummed.checksummed,
        file("${projectDir}/bin/write_track_record.py", checkIfExists: true))

    emit:
    results = records.results
    versions = checksummed.versions.mix(records.versions)
}

workflow PREPARE_SCALLOP_GENE_MODEL_TRACKS {
    take:
    scallop_entities // tuple [meta, bam, bai, chrom_sizes]

    main:
    assembled = SCALLOP(scallop_entities)
    prepared = PREPARE_GENE_MODEL_TRACKS(assembled.gtf)

    emit:
    results = prepared.results
    versions = assembled.versions.mix(prepared.versions)
}
