process INDELPROCESS {
    tag "${meta.id}"
    label 'process_single'

    // Indel-process check (D64; bin/indel_process.py, in-house): the per-gene test of Rheinbay et al.
    // 2020 (Supplementary Information section 19) for localized indel hypermutation (share of 2-5 base
    // indels and indel rate against all protein-coding and lncRNA genes, binomial tests, q < 0.1 in
    // both), and per element of the consensus table its indel counts, distinct indel sites and whether
    // a flagged gene overlaps it, with and without the element's own indels. Tables only: nothing is
    // filtered or re-ranked. Run with --test_indels when a GENCODE GTF is available.
    // ghcr.io/khalofx/noncodingdrivers-utils:1.0.1 (containers/utils), pinned by digest
    container 'ghcr.io/khalofx/noncodingdrivers-utils@sha256:9c8a5f128d8c64e581c977d58950ac700b6aabf9903e40af77e2e25db6599c6f'

    input:
    tuple val(meta), path(mutations), path(consensus)   // canonical cohort table; consensus table of COMBINEPVALUES
    tuple val(meta2), path(elements)                    // element catalogue, headerless BED (chrom start end id)
    path gtf                                            // GENCODE GTF (plain or .gz) with gene records

    output:
    tuple val(meta), path("*.indel_process.genes.tsv"),           emit: genes
    tuple val(meta), path("*.indel_process.element_summary.tsv"), emit: elements
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    indel_process.py \\
        --mutations ${mutations} \\
        --gtf ${gtf} \\
        --elements ${elements} \\
        --consensus ${consensus} \\
        --genes-out ${prefix}.indel_process.genes.tsv \\
        --elements-out ${prefix}.indel_process.element_summary.tsv \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'gene_id\\tgene_name\\tindel_process\\n' > ${prefix}.indel_process.genes.tsv
    printf 'element_id\\tindel_process_status\\n' > ${prefix}.indel_process.element_summary.tsv
    """
}
