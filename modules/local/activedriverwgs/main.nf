process ACTIVEDRIVERWGS {
    tag "${meta.id}"
    label 'process_high'

    // No Conda package exists for ActiveDriverWGS (CRAN only). Checked 2026-10-20: no recipe
    // in bioconda-recipes (b95d6dd); absent from conda-forge noarch and linux-64 repodata.
    // So this module has no conda directive.
    // The image is built from containers/activedriverwgs/Dockerfile (R 4.5.3 + CRAN
    // ActiveDriverWGS 1.2.1 + BSgenome.Hsapiens.UCSC.hg38 1.4.5).
    // ghcr.io/khalofx/noncodingdrivers-activedriverwgs:1.2.1, pinned by digest
    container 'ghcr.io/khalofx/noncodingdrivers-activedriverwgs@sha256:56d69a0bb7489510a314fb812f0d5758926b637761cf7bf6708f8d7ebd82d5c7'

    input:
    tuple val(meta), path(mutations)     // canonical cohort table: sample chrom pos ref alt vtype (GRCh38, chr-prefixed)
    tuple val(meta2), path(elements)     // CDS-excluded element catalogue, headerless BED (>= 4 columns)

    output:
    tuple val(meta), path("${prefix}.activedriverwgs.tsv"),          emit: results
    tuple val(meta), path("${prefix}.activedriverwgs.untested.txt"), emit: untested, optional: true
    tuple val("${task.process}"), val('activedriverwgs'), eval('cat activedriverwgs.version.txt'), topic: versions, emit: versions_activedriverwgs
    tuple val("${task.process}"), val('r-base'), eval('cat r.version.txt'), topic: versions, emit: versions_r

    when:
    task.ext.when == null || task.ext.when

    script:
    if (meta.strict_audit && !task.container.toString().replaceFirst(/^docker:\/\//, '').equals('ghcr.io/khalofx/noncodingdrivers-activedriverwgs@sha256:56d69a0bb7489510a314fb812f0d5758926b637761cf7bf6708f8d7ebd82d5c7')) {
        error('Unexpected resolved strict container')
    }
    def args = task.ext.args ?: ''              // --ref-genome hg38 --shard-size N (conf/modules.config)
    def test_indels    = task.ext.test_indels ? 1 : 0   // --test_indels (conf/modules.config)
    def indel_max_size = task.ext.indel_max_size ?: 20  // --indel_max_size
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    Rscript -e "cat(as.character(packageVersion('ActiveDriverWGS')))" > activedriverwgs.version.txt
    Rscript -e "cat(paste(R.version\\\$major, R.version\\\$minor, sep='.'))" > r.version.txt

    # Canonical table -> ActiveDriverWGS input (chr, pos1, pos2, ref, alt, patient) on the 24 standard
    # chromosomes. SNVs (single-base ACGT on both sides): pos1 == pos2.
    # With test_indels=1 (--test_indels) also the INS and DEL rows of at most indel_max_size bases, in
    # the package's '-' notation, which is the notation of the canonical table: a deletion spans its
    # deleted bases (pos1 = pos, pos2 = pos + length - 1), so the package counts it in every element it
    # overlaps; an insertion sits on its anchor base (pos1 = pos2 = pos). Indel alleles must be
    # upper-case ACGT: one malformed row fails a whole shard. Multi-base substitutions (DNP, TNP, ONP,
    # COMPLEX) are never passed: ActiveDriverWGS would count them as indels.
    awk -v test_indels=${test_indels} -v indel_max_size=${indel_max_size} \\
        'BEGIN{FS=OFS="\\t"; print "chr","pos1","pos2","ref","alt","patient";
              for(i=1;i<=22;i++) ok["chr"i]=1; ok["chrX"]=1; ok["chrY"]=1}
         NR==1{for(i=1;i<=NF;i++)c[\$i]=i; next}
         {
           chr=\$c["chrom"]; ref=\$c["ref"]; alt=\$c["alt"];
           if(!(chr in ok)) next;
           if(ref ~ /^[ACGTacgt]\$/ && alt ~ /^[ACGTacgt]\$/){
             print chr,\$c["pos"],\$c["pos"],ref,alt,\$c["sample"]; next
           }
           if(!test_indels) next;
           if(\$c["vtype"]=="DEL" && alt=="-" && ref ~ /^[ACGT]+\$/){
             if(length(ref) > indel_max_size+0){ n_long++; next }
             print chr,\$c["pos"],\$c["pos"]+length(ref)-1,ref,alt,\$c["sample"]; n_indel++
           } else if(\$c["vtype"]=="INS" && ref=="-" && alt ~ /^[ACGT]+\$/){
             if(length(alt) > indel_max_size+0){ n_long++; next }
             print chr,\$c["pos"],\$c["pos"],ref,alt,\$c["sample"]; n_indel++
           }
         }
         END{ if(test_indels) printf "ADWGS input: %d indel rows passed, %d indel rows longer than %d bases not passed\\n", n_indel, n_long, indel_max_size > "/dev/stderr" }' \\
        ${mutations} > adwgs_input.tsv

    # Element catalogue -> (chrom, start, end, id) on the 24 primary chromosomes; rows with
    # non-numeric or empty coordinates or ids are dropped, and an empty result fails the task.
    # ActiveDriverWGS reads elements as closed 1-based ranges (IRanges(start, end)), so the BED start
    # is passed as start + 1: it then tests the bases of the half-open BED interval, as the other
    # callers do (C5). Passed unchanged, the base 5' of every fragment was counted as well.
    awk 'BEGIN{FS=OFS="\\t"; for(i=1;i<=22;i++) p[i ""]=1; p["X"]=p["Y"]=1}
         {
           chrom=\$1; sub(/^chr/, "", chrom);
           if(!(chrom in p)) next;
           if(\$2 !~ /^[0-9]+\$/ || \$3 !~ /^[0-9]+\$/ || \$3+0 <= \$2+0 || \$4 == "") next;
           print "chr" chrom, \$2 + 1, \$3, \$4; n++
         }
         END{ if(n == 0){ print "ERROR: no valid primary-chromosome elements" > "/dev/stderr"; exit 2 } }' \\
        ${elements} > adwgs_elements.bed

    run_activedriverwgs.R \\
        --mutations adwgs_input.tsv \\
        --elements adwgs_elements.bed \\
        --out ${prefix}.activedriverwgs.tsv \\
        --cores ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    // Stub runs need no R: the version files hold fixed strings here; real runs write them
    // from the R installation actually used (script block above).
    """
    touch ${prefix}.activedriverwgs.tsv
    touch ${prefix}.activedriverwgs.untested.txt
    echo "1.2.1" > activedriverwgs.version.txt
    echo "4.5.3" > r.version.txt
    """
}
