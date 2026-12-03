include { TYPED_AXIS } from '../modules/typed_axis.nf'
include { PEPTIDE_UNIQUENESS } from '../modules/peptide_uniqueness.nf'
include { FANBACK_PEPTIDE_AXIS } from '../modules/fanback_peptide_axis.nf'
include { HLA_PRESENTATION } from '../modules/hla_presentation.nf'
include { FANBACK_HLA_AXIS } from '../modules/fanback_hla_axis.nf'

workflow PEPTIDE_AXES {
    take:
    peptides // [meta(peptide), peptide.json]
    proteome // [meta, GENCODE proteome FASTA]
    instances // [meta(instance), reconciled instances]

    main:
    PEPTIDE_UNIQUENESS(peptides, proteome)
    FANBACK_PEPTIDE_AXIS(instances, PEPTIDE_UNIQUENESS.out.results)
        hla_axes = channel.empty()
        hla_versions = channel.empty()
        axis_names = params.hla_prediction_results ? ['peptide_features', 'structure', 'detectability'] : ['peptide_features', 'structure', 'detectability', 'hla_presentation']
        if (params.hla_prediction_results) {
            hla_predictions = channel.value(file(params.hla_prediction_results, checkIfExists: true))
            HLA_PRESENTATION(peptides, hla_predictions)
            FANBACK_HLA_AXIS(instances, HLA_PRESENTATION.out.results)
            hla_axes = FANBACK_HLA_AXIS.out.axis
            hla_versions = HLA_PRESENTATION.out.versions.concat(FANBACK_HLA_AXIS.out.versions)
        }
        requests = instances.combine(channel.fromList(axis_names))
        .map { meta, file, axis -> tuple(meta, axis, file) }
    TYPED_AXIS(requests)

    emit:
        axes = TYPED_AXIS.out.axis.concat(FANBACK_PEPTIDE_AXIS.out.axis.map { meta, file -> tuple(meta, 'peptide_uniqueness', file) }).concat(hla_axes.map { meta, file -> tuple(meta, 'hla_presentation', file) })
        versions = TYPED_AXIS.out.versions.concat(PEPTIDE_UNIQUENESS.out.versions).concat(FANBACK_PEPTIDE_AXIS.out.versions).concat(hla_versions)
}
