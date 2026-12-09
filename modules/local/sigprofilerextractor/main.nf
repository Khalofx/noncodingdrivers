process SIGPROFILEREXTRACTOR {
    tag "${meta.id}"
    label 'process_high'

    // SigProfilerExtractor 1.6.1 (BSD-2-Clause) on the SBS96 matrix of SBS96MATRIX: de novo
    // extraction and its decomposition to COSMIC (SigProfilerAssignment 1.1.6). Cohort-level QC only;
    // nothing downstream reads it. Matrix input: no SigProfiler reference genome is installed.
    //  --cpu, --assignment_cpu: the task's CPUs (without them SigProfilerExtractor starts one worker
    //    per core of the node).
    //  --volume: a task folder for SigProfilerAssignment's COSMIC plot templates (the image is
    //    read-only).
    //  --seeds: a Seeds.txt holding the pipeline's --seed as root seed, so the run is reproducible.
    // No conda directive: the image pins the CPU-only PyTorch wheel (containers/sigprofiler).
    // ghcr.io/khalofx/noncodingdrivers-sigprofiler:1.6.1, pinned by digest
    container 'ghcr.io/khalofx/noncodingdrivers-sigprofiler@sha256:16f962d8d7f649b1d1dbfe6f69ba2143cf9ac19db55e7098bdfab785c30d33c5'

    input:
    tuple val(meta), path(matrix)
    val(seed)

    output:
    tuple val(meta), path("${prefix}", type: 'dir'), emit: results
    tuple val(meta), path("${prefix}.COSMIC_SBS96_Activities.txt"), emit: activities
    tuple val("${task.process}"), val('sigprofilerextractor'), eval('cat sigprofilerextractor.version.txt'), topic: versions, emit: versions_sigprofilerextractor
    tuple val("${task.process}"), val('sigprofilerassignment'), eval('cat sigprofilerassignment.version.txt'), topic: versions, emit: versions_sigprofilerassignment

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    python -c "import importlib.metadata as m; print(m.version('SigProfilerExtractor'))" > sigprofilerextractor.version.txt
    python -c "import importlib.metadata as m; print(m.version('SigProfilerAssignment'))" > sigprofilerassignment.version.txt
    mkdir -p sp_volume .matplotlib
    export MPLCONFIGDIR=\$PWD/.matplotlib
    printf '\\tSeed\\n0\\t%s\\n' ${seed} > Seeds.txt

    SigProfilerExtractor sigprofilerextractor matrix ${prefix} ${matrix} \\
        --reference_genome GRCh38 \\
        --opportunity_genome GRCh38 \\
        --context_type 96 \\
        --seeds Seeds.txt \\
        --cpu ${task.cpus} \\
        --assignment_cpu ${task.cpus} \\
        --volume \$PWD/sp_volume \\
        ${args}

    cp ${prefix}/SBS96/Suggested_Solution/COSMIC_SBS96_Decomposed_Solution/Activities/COSMIC_SBS96_Activities.txt \\
        ${prefix}.COSMIC_SBS96_Activities.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}/SBS96/Suggested_Solution/COSMIC_SBS96_Decomposed_Solution/Activities
    printf 'Samples\\n' > ${prefix}/SBS96/Suggested_Solution/COSMIC_SBS96_Decomposed_Solution/Activities/COSMIC_SBS96_Activities.txt
    cp ${prefix}/SBS96/Suggested_Solution/COSMIC_SBS96_Decomposed_Solution/Activities/COSMIC_SBS96_Activities.txt ${prefix}.COSMIC_SBS96_Activities.txt
    echo "1.6.1" > sigprofilerextractor.version.txt
    echo "1.1.6" > sigprofilerassignment.version.txt
    """
}
