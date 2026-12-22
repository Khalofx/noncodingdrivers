process GENOMEIDENTITY {
    tag 'hg38'
    label 'process_medium'
    cache 'deep'
    container 'ghcr.io/khalofx/noncodingdrivers-activedriverwgs@sha256:56d69a0bb7489510a314fb812f0d5758926b637761cf7bf6708f8d7ebd82d5c7'

    input:
    path(bundle, stageAs: 'bundle')

    output:
    path('identity.tsv'), emit: identity
    tuple val("${task.process}"), val('bsgenome.hsapiens.ucsc.hg38'), eval("Rscript -e 'cat(as.character(packageVersion(\"BSgenome.Hsapiens.UCSC.hg38\")))'"), topic: versions, emit: versions_genome

    when:
    task.ext.when == null || task.ext.when

    script:
    if (!task.container.toString().replaceFirst(/^docker:\/\//, '').equals('ghcr.io/khalofx/noncodingdrivers-activedriverwgs@sha256:56d69a0bb7489510a314fb812f0d5758926b637761cf7bf6708f8d7ebd82d5c7')) {
        error('Unexpected resolved strict container')
    }
    """
    Rscript - <<'RSCRIPT' > identity.tsv
    suppressPackageStartupMessages(library(BSgenome.Hsapiens.UCSC.hg38))
    fai <- read.delim("bundle/genome.fa.fai", header=FALSE)
    for (i in seq_len(nrow(fai))) {
        chrom <- fai[i, 1]
        n <- fai[i, 2]
        stopifnot(chrom %in% paste0("chr", 1:22), n > 0, n <= seqlengths(Hsapiens)[chrom])
        s <- as.character(getSeq(Hsapiens, chrom, start=1, end=n))
        tmp <- tempfile()
        writeChar(s, tmp, eos=NULL, useBytes=TRUE)
        sha <- strsplit(system2("sha256sum", tmp, stdout=TRUE), " ")[[1]][1]
        unlink(tmp)
        cat(chrom, n, sha, "\\n")
    }
    RSCRIPT
    """
}
