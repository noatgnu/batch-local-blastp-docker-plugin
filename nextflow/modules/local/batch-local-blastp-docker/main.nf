process BATCH-LOCAL-BLASTP-DOCKER {
    label 'process_medium'

    container "${ workflow.containerEngine == 'singularity' ?
        'batch-local-blastp-docker:1.0.0' :
        'batch-local-blastp-docker:1.0.0' }"

    input:
    path peptide_file
    val sequence_column
    path database_fasta
    val database_url
    val database_name
    val evalue
    val max_hits
    val min_identity
    val num_threads

    output:
    
    path "aggregated_results.tsv", emit: aggregated_results
    path "top_hits.tsv", emit: top_hits
    path "high_identity_hits.tsv", emit: high_confidence
    path "summary_report.txt", emit: summary_report
    path "gene_summary.tsv", emit: gene_summary
    path "versions.yml", emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    # Build arguments dynamically to match CauldronGO PluginExecutor logic
    ARG_LIST=()

    
    # Mapping for database_name
    VAL=${ database_name }
    if [ ! -z "\$VAL" ] && [ "\$VAL" != "null" ]; then
        ARG_LIST+=("--database_name" "\$VAL")
    fi
    
    # Mapping for evalue
    VAL=${ evalue }
    if [ ! -z "\$VAL" ] && [ "\$VAL" != "null" ]; then
        ARG_LIST+=("--evalue" "\$VAL")
    fi
    
    # Mapping for num_threads
    VAL=${ num_threads }
    if [ ! -z "\$VAL" ] && [ "\$VAL" != "null" ]; then
        ARG_LIST+=("--num_threads" "\$VAL")
    fi
    
    # Mapping for peptide_file
    VAL=${ peptide_file }
    if [ ! -z "\$VAL" ] && [ "\$VAL" != "null" ]; then
        ARG_LIST+=("--peptide_file" "\$VAL")
    fi
    
    # Mapping for sequence_column
    VAL=${ sequence_column }
    if [ ! -z "\$VAL" ] && [ "\$VAL" != "null" ]; then
        ARG_LIST+=("--sequence_column" "\$VAL")
    fi
    
    # Mapping for database_url
    VAL=${ database_url }
    if [ ! -z "\$VAL" ] && [ "\$VAL" != "null" ]; then
        ARG_LIST+=("--database_url" "\$VAL")
    fi
    
    # Mapping for max_hits
    VAL=${ max_hits }
    if [ ! -z "\$VAL" ] && [ "\$VAL" != "null" ]; then
        ARG_LIST+=("--max_hits" "\$VAL")
    fi
    
    # Mapping for min_identity
    VAL=${ min_identity }
    if [ ! -z "\$VAL" ] && [ "\$VAL" != "null" ]; then
        ARG_LIST+=("--min_identity" "\$VAL")
    fi
    
    # Mapping for database_fasta
    VAL=${ database_fasta }
    if [ ! -z "\$VAL" ] && [ "\$VAL" != "null" ]; then
        ARG_LIST+=("--database_fasta" "\$VAL")
    fi
    
    blastp_runner.py \
        "\${ARG_LIST[@]}" \
        --output_dir . \
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        Batch Local BLASTP Analysis (Docker): 1.0.0
    END_VERSIONS
    """
}
