#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { BATCH-LOCAL-BLASTP-DOCKER } from './modules/local/batch-local-blastp-docker/main'

workflow BATCH-LOCAL-BLASTP-DOCKER {
    main:
    BATCH-LOCAL-BLASTP-DOCKER (
        params.peptide_file ? Channel.fromPath(params.peptide_file).collect() : Channel.of([]),
        params.sequence_column,
        params.database_fasta ? Channel.fromPath(params.database_fasta).collect() : Channel.of([]),
        params.database_url,
        params.database_name,
        params.evalue,
        params.max_hits,
        params.min_identity,
        params.num_threads,
    )
}

workflow {
    BATCH-LOCAL-BLASTP-DOCKER ()
}
