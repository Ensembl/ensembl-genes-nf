#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { validateParameters } from 'plugin/nf-schema'
include { TRANSLON_CHARACTERISATION } from './workflows/translon_characterisation.nf'

workflow {
    validateParameters()

    if (params.hla_prediction_results) {
        def required_hla_metadata = [
            'hla_predictor': params.hla_predictor,
            'hla_predictor_version': params.hla_predictor_version,
            'hla_allele_panel': params.hla_allele_panel,
            'hla_binding_threshold': params.hla_binding_threshold,
        ]
        def missing_hla_metadata = required_hla_metadata.findAll { key, value -> !value }.keySet()
        if (missing_hla_metadata) {
            error "--hla_prediction_results requires: ${missing_hla_metadata.join(', ')}"
        }
    }

    TRANSLON_CHARACTERISATION(
        channel.value(tuple([id: 'interval-input'], file(params.intervals, checkIfExists: true))),
        channel.value(file(params.gencode_gff3, checkIfExists: true)),
        channel.value(tuple([id: 'verdict-input'], file(params.translation_verdicts, checkIfExists: true))),
        channel.value(file(params.proteome_fasta, checkIfExists: true)),
        channel.value(file(params.genome_fasta, checkIfExists: true))
    )
}
