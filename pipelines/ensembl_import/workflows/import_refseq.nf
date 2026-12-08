include { IMPORT_REFSEQ_TO_CORE } from '../subworkflows/import_refseq_to_core.nf'
include { IMPORT_REPEATMASKER } from '../subworkflows/import_repeatmasker.nf'
include { GET_METADATA_CORE } from '../subworkflows/get_metadata_core.nf'
include { PREPARE_STATS_INPUT } from '../modules/prepare_stats_input.nf'
include { COMBINE_STATS_INPUT } from '../modules/combine_stats_input.nf'
include { SET_CORE_GENEBUILD_METADATA } from '../modules/set_core_genebuild_metadata.nf'
include { PREPARE_CORE_RENAME } from '../modules/prepare_core_rename.nf'
include { COMBINE_CORE_RENAME } from '../modules/combine_core_rename.nf'
include { REGISTRY_TRACKER_START } from '../modules/registry_tracker_start.nf'
include { REGISTRY_TRACKER_COMPLETE } from '../modules/registry_tracker_complete.nf'

workflow IMPORT_REFSEQ {

    take:
        // channel: val(meta)
        //   meta: [id: RefSeq assembly accession, species: binomial species name]
        samples_ch

        // value channel: tuple val(db_host), val(db_port), val(db_user),
        // val(db_password), val(db_read_user)
        db_config_ch

        // value channel: tuple val(registry_host), val(registry_port),
        // val(registry_user), val(registry_password), val(registry_database)
        registry_config_ch

        // value: whether to create and complete registry import-status rows
        run_registry_tracking

    main:

        if (run_registry_tracking) {
            REGISTRY_TRACKER_START(samples_ch, registry_config_ch)

            samples_with_registry_status_ch = REGISTRY_TRACKER_START.out.started
                .map { meta, import_status_file ->
                    meta + [registry_import_status_id: import_status_file.text.trim()]
                }
        } else {
            samples_with_registry_status_ch = samples_ch
        }

        IMPORT_REFSEQ_TO_CORE(samples_with_registry_status_ch, db_config_ch)

        db_write_config_ch = db_config_ch.map { db_host, db_port, db_user, db_password, _db_read_user ->
            tuple(db_host, db_port, db_user, db_password)
        }

        SET_CORE_GENEBUILD_METADATA(
            IMPORT_REFSEQ_TO_CORE.out.loaded_refseq,
            db_write_config_ch
        )

        IMPORT_REPEATMASKER(
            IMPORT_REFSEQ_TO_CORE.out.loaded_refseq,
            IMPORT_REFSEQ_TO_CORE.out.assembly_report,
            db_config_ch
        )

        GET_METADATA_CORE(
            SET_CORE_GENEBUILD_METADATA.out.updated.map { meta, db_host, metadata_file ->
                def metadata = new groovy.json.JsonSlurper().parseText(metadata_file.text)
                tuple(
                    meta + [
                        core_server: db_host,
                        genebuild_version: metadata.genebuild_version,
                        last_geneset_update: metadata.last_geneset_update,
                    ],
                    metadata_file,
                )
            },
            db_config_ch
        )

        core_genome_ready = IMPORT_REFSEQ_TO_CORE.out.genome
            .map { meta, genome -> tuple(meta.id, genome) }

        taxonomy_ready = GET_METADATA_CORE.out.taxonomy_loaded
            .map { meta, taxonomy_marker -> tuple(meta.id, meta, taxonomy_marker) }

        repeatmasker_ready = IMPORT_REPEATMASKER.out.completed
            .map { meta, repeatmasker_marker -> tuple(meta.id, repeatmasker_marker) }

        import_ready = core_genome_ready
            .join(taxonomy_ready)
            .join(repeatmasker_ready)
            .map { _id, genome, meta, _taxonomy_marker, _repeatmasker_marker -> tuple(meta, genome) }

        PREPARE_CORE_RENAME(
            import_ready.map { meta, _genome -> meta }
        )

        if (run_registry_tracking) {
            REGISTRY_TRACKER_COMPLETE(
                PREPARE_CORE_RENAME.out.csv.map { meta, _core_rename_csv -> meta },
                registry_config_ch
            )
        }

        combined_core_rename = COMBINE_CORE_RENAME(
            PREPARE_CORE_RENAME.out.csv.map { _meta, csv -> csv }.collect()
        )

        PREPARE_STATS_INPUT(
            import_ready
        )
        combined_stats_input = COMBINE_STATS_INPUT(PREPARE_STATS_INPUT.out.csv.collect())

        versions_ch = IMPORT_REFSEQ_TO_CORE.out.versions
            .mix(IMPORT_REPEATMASKER.out.versions)
            .mix(GET_METADATA_CORE.out.versions)
            .mix(PREPARE_STATS_INPUT.out.versions)
            .mix(COMBINE_STATS_INPUT.out.versions)
            .mix(SET_CORE_GENEBUILD_METADATA.out.versions)
            .mix(PREPARE_CORE_RENAME.out.versions)
            .mix(COMBINE_CORE_RENAME.out.versions)

        if (run_registry_tracking) {
            versions_ch = versions_ch
                .mix(REGISTRY_TRACKER_START.out.versions)
                .mix(REGISTRY_TRACKER_COMPLETE.out.versions)
        }

    emit:
        loaded_refseq = IMPORT_REFSEQ_TO_CORE.out.loaded_refseq
        stats_input = combined_stats_input.csv
        taxonomy_loaded = GET_METADATA_CORE.out.taxonomy_loaded
        core_rename = combined_core_rename.csv
        versions = versions_ch
    }
