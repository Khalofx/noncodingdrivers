process CROSSCOHORTSUMMARY {
    tag "${meta.id}"
    label 'process_single'

    // Cross-cohort summary (D69; in-house, descriptive): for a run with two or more cohorts
    // (pooled cohorts included), the cohorts and pools in which each significant element is
    // significant, written by bin/cross_cohort_summary.py from the consensus tables only.
    // No conda directive: the script is pipeline-owned; the utils image carries its python.
    // ghcr.io/khalofx/noncodingdrivers-utils:1.0.1 (containers/utils), pinned by digest
    container 'ghcr.io/khalofx/noncodingdrivers-utils@sha256:9c8a5f128d8c64e581c977d58950ac700b6aabf9903e40af77e2e25db6599c6f'

    input:
    tuple val(meta), path(consensus, stageAs: 'consensus/*')
    path(pool_members, stageAs: 'pools/*')

    output:
    tuple val(meta), path("cross_cohort_elements.tsv")              , emit: elements
    tuple val(meta), path("cross_cohort_long.tsv")                  , emit: long_table
    tuple val(meta), path("noncodingdrivers_cross_cohort_mqc.yaml") , emit: mqc
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    // Sorted by name, so the command line does not depend on which cohort finished first
    def tables = [ consensus ].flatten().sort { table -> table.name }.join(' ')
    def pools  = [ pool_members ].flatten().findAll { table -> table }.sort { table -> table.name }
    def pool_args = pools ? "--pool-members ${pools.join(' ')}" : ''
    """
    cross_cohort_summary.py \\
        --consensus ${tables} \\
        ${pool_args} \\
        --outdir . \\
        ${args}
    """

    stub:
    """
    printf 'element_id\\telement_class\\tn_cohorts\\tn_cohorts_tested\\tn_cohorts_significant\\tcohorts_significant\\tn_pools\\tn_pools_tested\\tn_pools_significant\\tpools_significant\\tpooling_status\\tmin_consensus_q\\tmin_consensus_q_in\\n' > cross_cohort_elements.tsv
    printf 'element_id\\tcohort\\tcohort_type\\tpool_members\\ttested\\tcombination_method\\tcombination_p\\tconsensus_q\\tis_consensus\\tcaller_support\\tn_members_tested\\tn_members_significant\\n' > cross_cohort_long.tsv
    printf 'id: "noncodingdrivers_cross_cohort"\\nsection_name: "stub"\\nplot_type: "table"\\ndata:\\n    "stub":\\n        significant: 0\\n' > noncodingdrivers_cross_cohort_mqc.yaml
    """
}
