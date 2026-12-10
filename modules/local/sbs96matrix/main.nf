process SBS96MATRIX {
    tag "${meta.id}"
    label 'process_low'

    // Per-sample SBS96 counts of the cohort table on the pipeline's GRCh38 FASTA (bin/sbs96_matrix.py),
    // the input of the SigProfiler steps. SigProfilerMatrixGenerator counts only on its own
    // registered, checksum-verified GRCh38; the script applies MatrixGenerator 1.6.0's rules on the
    // reference every other step uses (docs/validation.md).
    // No conda directive: the utils image carries python, numpy and pandas.
    // ghcr.io/khalofx/noncodingdrivers-utils:1.0.1 (containers/utils), pinned by digest
    container 'ghcr.io/khalofx/noncodingdrivers-utils@sha256:9c8a5f128d8c64e581c977d58950ac700b6aabf9903e40af77e2e25db6599c6f'

    input:
    tuple val(meta), path(mutations)
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("${prefix}.SBS96.tsv"), emit: matrix
    tuple val(meta), path("${prefix}.sbs96_mutations.tsv"), emit: mutations
    tuple val(meta), path("${prefix}.sbs96_summary.tsv"), emit: summary
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    sbs96_matrix.py \\
        --mutations ${mutations} \\
        --fasta ${fasta} \\
        --fai ${fai} \\
        --prefix ${prefix} \\
        --summary ${prefix}.sbs96_summary.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'MutationType\\n' > ${prefix}.SBS96.tsv
    printf 'sample\\tchrom\\tpos\\tref\\talt\\tMutationType\\n' > ${prefix}.sbs96_mutations.tsv
    printf 'metric\\tvalue\\nsnvs_counted\\t0\\n' > ${prefix}.sbs96_summary.tsv
    """
}
