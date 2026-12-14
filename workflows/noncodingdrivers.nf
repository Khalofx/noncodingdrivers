/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_noncodingdrivers_pipeline'
include { CSVTK_CONCAT as COHORT_CONCAT     } from '../modules/nf-core/csvtk/concat/main'
include { GAWK as COHORT_DEDUP              } from '../modules/nf-core/gawk/main'
include { COHORT_FILTER                     } from '../modules/local/cohortfilter'
include { UNTAR as UNTAR_ONCODRIVEFML_GENOME } from '../modules/nf-core/untar/main'
include { DRIVER_DISCOVERY                  } from '../subworkflows/local/driver_discovery'
include { RUNSUMMARYMQC                     } from '../modules/local/runsummarymqc'
include { GAWK as GENE_TSS                  } from '../modules/nf-core/gawk/main'
include { SBS96MATRIX                       } from '../modules/local/sbs96matrix/main'
include { SIGPROFILEREXTRACTOR              } from '../modules/local/sigprofilerextractor/main'
include { EXPLAIN                           } from '../subworkflows/local/explain'
include { peakFileMeta                      } from '../subworkflows/local/utils_nfcore_noncodingdrivers_pipeline'
include { resolveReferences                 } from '../subworkflows/local/utils_nfcore_noncodingdrivers_pipeline'
include { INPUT_HARMONISATION               } from '../subworkflows/local/input_harmonisation'
include { VARIANT_FLAGS                     } from '../subworkflows/local/variant_flags'
include { NULL_CALIBRATION                  } from '../subworkflows/local/null_calibration'
include { POSTFILTERFLAGS                   } from '../modules/local/postfilterflags'
include { INDELPROCESS                      } from '../modules/local/indelprocess'
include { WRITEDRIVEREVIDENCE               } from '../modules/local/writedriverevidence'
// Context layers last: Nextflow numbers eval() outputs in include order, so a component included
// earlier would rename the eval outputs, and change the task hashes, of every later process
include { enhancerGeneFiles                 } from '../subworkflows/local/utils_nfcore_noncodingdrivers_pipeline'
include { ccreCelltypeFiles                 } from '../subworkflows/local/utils_nfcore_noncodingdrivers_pipeline'
include { CONTEXT_LAYERS                    } from '../subworkflows/local/context_layers'
// Pooled cohorts and the cross-cohort summary (D69): included after everything else for the same reason
include { resolvePools                      } from '../subworkflows/local/utils_nfcore_noncodingdrivers_pipeline'
include { removedSamples                    } from '../subworkflows/local/utils_nfcore_noncodingdrivers_pipeline'
include { samplesheetCohortTypes            } from '../subworkflows/local/utils_nfcore_noncodingdrivers_pipeline'
include { CSVTK_CONCAT as POOL_CONCAT       } from '../modules/nf-core/csvtk/concat/main'
include { GAWK as POOL_DEDUP                } from '../modules/nf-core/gawk/main'
include { COHORT_FILTER as POOL_FILTER      } from '../modules/local/cohortfilter'
include { CROSSCOHORTSUMMARY                } from '../modules/local/crosscohortsummary'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NONCODINGDRIVERS {

    take:
    ch_samplesheet // channel: [ val(meta), mutations, vcf, index, maf ] read in from --input
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // Reference set of the run: datasheet assets/references/<genome>.yml with explicit
    // parameters taking precedence (PIPELINE_INITIALISATION has validated it)
    //
    def refs = resolveReferences()

    def ch_rows = ch_samplesheet.branch { meta, _mutations, _vcf, _index, _maf ->
        mutations: meta.entry == 'mutations'
        variants: true
    }

    //
    // SUBWORKFLOW: vcf, sarek and maf rows -> per-sample canonical tables and PASS VCFs (GRCh38).
    // Each row first passes the assembly check against the FASTA of its declared build.
    //
    def ch_harmonised  = channel.empty()
    def ch_sample_vcfs = channel.empty()
    if (refs.fasta) {
        def ch_fasta = channel.value([ [ id: 'GRCh38' ], file(refs.fasta, checkIfExists: true), file(refs.fasta_fai, checkIfExists: true) ])
        def ch_dict  = channel.value(params.allow_hg19_liftover
            ? [ [ id: 'GRCh38' ], file(refs.fasta_dict, checkIfExists: true) ]
            : [ [:], [] ])
        def ch_source = channel.value(params.allow_hg19_liftover && refs.liftover_source_fasta
            ? [ [ id: 'hg19' ], file(refs.liftover_source_fasta, checkIfExists: true), file(refs.liftover_source_fai, checkIfExists: true) ]
            : [ [:], [], [] ])
        def ch_chain = channel.value(params.allow_hg19_liftover && refs.liftover_chain
            ? [ [ id: 'hg19ToHg38' ], file(refs.liftover_chain, checkIfExists: true) ]
            : [ [:], [] ])
        INPUT_HARMONISATION(
            ch_rows.variants.map { meta, _mutations, vcf, index, maf -> [ meta, vcf, index, maf ] },
            ch_fasta,
            ch_dict,
            ch_source,
            ch_chain,
            file(refs.rename_chrs, checkIfExists: true),
            params.assembly_min_match,
            params.assembly_min_records
        )
        ch_harmonised = INPUT_HARMONISATION.out.mutations
        // Per-sample PASS VCFs (MutEnricher); grouped per cohort after the hypermutator filter below
        ch_sample_vcfs = INPUT_HARMONISATION.out.vcf
    }

    //
    // One canonical mutation table per cohort. csvtk concat aligns the tables by column name;
    // a gawk program (conf/modules.config) then drops exact duplicate rows. Every row keeps its
    // sample column, so donors stay distinct after the merge. mutations rows enter as given;
    // vcf, sarek and maf rows enter as the per-sample tables of INPUT_HARMONISATION.
    //
    def ch_cohort_tables = ch_rows.mutations
        .map { meta, mutations, _vcf, _index, _maf -> [ meta.cohort, mutations ] }
        .mix(ch_harmonised.map { meta, table -> [ meta.cohort, table ] })
        .groupTuple()
        .map { cohort, tables -> [ [ id: cohort, cohort: cohort, assembly: 'GRCh38' ], tables.sort { table -> [ table.name, table.toString() ].join('\t') } ] }
    COHORT_CONCAT(ch_cohort_tables, 'tsv', 'tsv')
    COHORT_DEDUP(COHORT_CONCAT.out.csv.map { meta, tsv -> [ meta, tsv, 'mutations.tsv' ] }, [], false)

    //
    // Sample filters, applied once (D1, D2): every caller, the null calibration, the flags and
    // the signatures read the same samples. --hypermutator_filter intogen (default): more than
    // --hypermutator_min_mutations rows and above Q3 + --hypermutator_iqr_factor x IQR of the
    // cohort; cap; or none. Removed samples and their rows are published under mutations/.
    //
    // Donors (D1): the samplesheet donor column (vcf and sarek rows, one sample each) and
    // --donor_map; with donor information, one sample per donor is kept (the first in alphabetical
    // order) before the hypermutator rule. Samples without a donor are their own donor.
    def ch_sheet_donors = ch_samplesheet
        .filter { meta, _mutations, _vcf, _index, _maf -> meta.donor }
        .map { meta, _mutations, _vcf, _index, _maf -> [ meta.cohort, "${meta.id}\t${meta.donor}" ] }
        .collectFile(seed: "sample\tdonor\n", newLine: true, sort: true) { item -> [ "${item[0]}.samplesheet_donors.tsv", item[1] ] }
        .map { table -> [ table.name.replace('.samplesheet_donors.tsv', ''), table ] }
    def ch_filter_input = COHORT_DEDUP.out.output
        .map { meta, table -> [ meta.cohort, meta, table ] }
        .join(ch_sheet_donors, remainder: true)
        .map { _cohort, meta, table, donors -> [ meta, table, donors ?: [] ] }
    COHORT_FILTER(ch_filter_input, params.donor_map ? file(params.donor_map, checkIfExists: true) : [])
    def ch_mutations = COHORT_FILTER.out.mutations
    ch_multiqc_files = ch_multiqc_files.mix(COHORT_FILTER.out.mqc.map { _meta, mqc -> mqc })

    // MutEnricher (QC-only) reads the per-sample PASS VCFs of each cohort, without the samples
    // removed by the hypermutator filter
    def ch_removed_samples = COHORT_FILTER.out.sample_filter
        .map { meta, table -> [ meta.cohort, removedSamples(table) ] }
    // [ cohort, sample, vcf, tbi ] of the samples kept in their cohort
    def ch_kept_vcfs = ch_sample_vcfs
        .map { meta, vcf, tbi -> [ meta.cohort, meta.sample ?: meta.id, vcf, tbi ] }
        .combine(ch_removed_samples, by: 0)
        .filter { _cohort, sample, _vcf, _tbi, removed -> !(sample in removed) }
        .map { cohort, sample, vcf, tbi, _removed -> [ cohort, sample, vcf, tbi ] }
    def ch_cohort_vcfs = ch_kept_vcfs
        .map { cohort, _sample, vcf, tbi -> [ cohort, vcf, tbi ] }
        .groupTuple()
        .map { cohort, vcfs, tbis -> [ [ id: cohort, cohort: cohort, assembly: 'GRCh38' ], vcfs, tbis ] }

    //
    // Pooled cohorts (--pooled_cohorts; D69). A pool's table is its member cohorts' tables after
    // their own sample filters, concatenated, with exact duplicate rows dropped and the donor rule
    // applied over the whole pool. The hypermutator rule is not applied a second time: it is
    // defined within a cohort of one tumour type. The pool then joins the cohorts' channel, so
    // every later step treats it like a cohort (same meta keys). Without the parameter this block
    // creates no process.
    //
    def pools = resolvePools()
    // [ member cohort, pool ] for every member of every pool
    def ch_pool_of = channel.fromList(pools.collectMany { pool -> pool.cohorts.collect { cohort -> [ cohort, pool.pool ] } })
    def ch_pool_member_tables = channel.empty()
    if (pools) {
        def ch_pool_tables = COHORT_FILTER.out.mutations
            .map { meta, table -> [ meta.cohort, table ] }
            .combine(ch_pool_of, by: 0)
            .map { _cohort, table, pool -> [ pool, table ] }
            .groupTuple()
            .map { pool, tables -> [ [ id: pool, cohort: pool, assembly: 'GRCh38' ], tables.sort { table -> [ table.name, table.toString() ].join('\t') } ] }
        POOL_CONCAT(ch_pool_tables, 'tsv', 'tsv')
        POOL_DEDUP(POOL_CONCAT.out.csv.map { meta, tsv -> [ meta, tsv, 'mutations.tsv' ] }, [], false)
        // donors: the samplesheet donor tables of the members, and --donor_map
        def ch_pool_donors = ch_sheet_donors
            .combine(ch_pool_of, by: 0)
            .map { _cohort, donors, pool -> [ pool, donors ] }
            .groupTuple()
        POOL_FILTER(
            POOL_DEDUP.out.output
                .map { meta, table -> [ meta.cohort, meta, table ] }
                .join(ch_pool_donors, remainder: true)
                .map { _pool, meta, table, donors -> [ meta, table, donors ?: [] ] },
            params.donor_map ? file(params.donor_map, checkIfExists: true) : []
        )
        ch_mutations     = ch_mutations.mix(POOL_FILTER.out.mutations)
        ch_multiqc_files = ch_multiqc_files.mix(POOL_FILTER.out.mqc.map { _meta, mqc -> mqc })

        // MutEnricher: the members' kept VCFs, without the samples removed in the pool. The same
        // sample name in two members is one sample (its first file by path is kept).
        def ch_pool_removed = POOL_FILTER.out.sample_filter
            .map { meta, table -> [ meta.cohort, removedSamples(table) ] }
        def ch_pool_vcfs = ch_kept_vcfs
            .combine(ch_pool_of, by: 0)
            .map { _cohort, sample, vcf, tbi, pool -> [ pool, sample, vcf, tbi ] }
            .combine(ch_pool_removed, by: 0)
            .filter { _pool, sample, _vcf, _tbi, removed -> !(sample in removed) }
            .map { pool, sample, vcf, tbi, _removed -> [ pool, [ sample, vcf, tbi ] ] }
            .groupTuple()
            .map { pool, items ->
                def kept = items.sort { item -> item[1].toString() }.unique(false) { item -> item[0] }
                [ [ id: pool, cohort: pool, assembly: 'GRCh38' ], kept.collect { item -> item[1] }, kept.collect { item -> item[2] } ]
            }
        ch_cohort_vcfs = ch_cohort_vcfs.mix(ch_pool_vcfs)

        // mutations/<pool>.pool_members.tsv: the member cohorts of each pool and how each was selected
        ch_pool_member_tables = channel.fromList(pools)
            .map { pool -> [ "${pool.pool}.pool_members.tsv", pool.members.collect { member -> ([ pool.pool ] + member).join('\t') }.join('\n') ] }
            .collectFile(storeDir: "${outdir}/mutations", seed: "pool\tcohort\tcancer_type\tselected_by", newLine: true) { item -> [ item[0], item[1] ] }
    }

    //
    // References for the callers
    //
    def ch_elements = channel.value([ [ id: 'elements', assembly: 'GRCh38' ], file(refs.elements_bed, checkIfExists: true) ])
    // Class of every element id, for the per-class FDR (--fdr_scope class). Without a table the
    // q-values are computed over all elements of the cohort
    def element_classes = refs.element_classes ? file(refs.element_classes, checkIfExists: true) : []
    if (params.fdr_scope == 'class' && !refs.element_classes) {
        log.warn "FDR_SCOPE_NO_CLASS_TABLE: --fdr_scope class needs a class table (--element_classes, or element_classes in the datasheet for the default catalogue); none is set, so the q-values are computed over all elements of the cohort (fdr_scope = cohort in the consensus table)"
    }


    //
    // Variant flags: mask and germline flags per mutation row, element-level fractions and the
    // callable fraction of each element. Added files only; nothing downstream reads them for
    // ranking.
    //
    def ch_variant_flags = channel.empty()
    def ch_element_flags = channel.empty()
    if (params.run_variant_flags) {
        def germline = !params.skip_germline_flags
        VARIANT_FLAGS(
            ch_mutations,
            ch_elements,
            channel.value([
                [ id: 'masks' ],
                file(refs.blacklist_bed, checkIfExists: true),
                file(refs.segdup_bed, checkIfExists: true),
                file(refs.low_mappability_bed, checkIfExists: true),
                file(refs.umap_bed, checkIfExists: true)
            ]),
            germline ? channel.value([ [ id: 'gnomad' ], file(refs.gnomad_echtvar, checkIfExists: true) ]) : channel.empty(),
            germline ? channel.value([ [ id: 'GRCh38' ], file(refs.fasta, checkIfExists: true), file(refs.fasta_fai, checkIfExists: true) ]) : channel.empty(),
            file("${projectDir}/assets/awk", checkIfExists: true),
            germline
        )
        ch_variant_flags = VARIANT_FLAGS.out.variant_flags
        ch_element_flags = VARIANT_FLAGS.out.element_flags
    }
    def ch_ofml_score = channel.empty()
    def ofml_config   = []
    def bgdata_genome = []
    if (params.run_oncodrivefml) {
        ch_ofml_score = channel.value([
            [ id: 'oncodrivefml_score' ],
            file(params.oncodrivefml_score, checkIfExists: true),
            file("${params.oncodrivefml_score}.tbi", checkIfExists: true)
        ])
        ofml_config = file(params.oncodrivefml_conf ?: "${projectDir}/assets/oncodrivefml.CADD_GRCh38.conf", checkIfExists: true)
    }
    if (params.run_oncodrivefml || params.run_oncodriveclustl) {
        // Offline bgdata genome of OncodriveFML and OncodriveCLUSTL: a directory, or a .tar.gz of it
        // unpacked by the nf-core untar module
        if (refs.oncodrivefml_genome && refs.oncodrivefml_genome.toString().endsWith('.tar.gz')) {
            UNTAR_ONCODRIVEFML_GENOME(channel.of([ [ id: 'oncodrivefml_genome' ], file(refs.oncodrivefml_genome, checkIfExists: true) ]))
            bgdata_genome = UNTAR_ONCODRIVEFML_GENOME.out.untar.map { _meta, genome -> genome }.first()
        } else if (refs.oncodrivefml_genome) {
            bgdata_genome = file(refs.oncodrivefml_genome, checkIfExists: true)
        }
    }

    // MutEnricher (QC-only) reads the per-sample PASS VCFs of the vcf, sarek and maf rows
    // (ch_cohort_vcfs above); mutations-tier cohorts have no VCF and are not run through MutEnricher.
    def ch_mappable = params.run_mutenricher
        ? channel.value([
            [ id: 'mappable' ],
            file(params.mutenricher_mappable_regions, checkIfExists: true),
            file("${params.mutenricher_mappable_regions}.tbi", checkIfExists: true)
        ])
        : channel.empty()

    def callers = [
        params.run_activedriverwgs ? 'activedriverwgs' : null,
        params.run_oncodrivefml    ? 'oncodrivefml'    : null,
        params.run_oncodriveclustl ? 'oncodriveclustl' : null,
        params.run_mutenricher     ? 'mutenricher'     : null
    ].findAll { caller -> caller != null }
    // Callers harmonised and joined on element_id: combined or reported alongside (--consensus_callers)
    def harmonised_callers = callers.findAll { caller -> caller != 'mutenricher' }

    //
    // SUBWORKFLOW: callers -> harmonised calls -> anchored on element_id -> combined p-values
    //
    DRIVER_DISCOVERY(
        ch_mutations,
        ch_cohort_vcfs,
        ch_elements,
        ch_ofml_score,
        ofml_config,
        bgdata_genome,
        ch_mappable,
        callers,
        element_classes
    )

    //
    // MODULE: run summary for MultiQC (counts describing the run; no candidate ranking)
    //
    //
    // Null calibration (in-house, off by default): the same callers on SIMULATENULL copies of
    // each cohort; reported only
    //
    def ch_null_calibration = channel.empty()
    def ch_null_fpr         = channel.empty()
    if (params.run_null_calibration) {
        NULL_CALIBRATION(
            ch_mutations,
            DRIVER_DISCOVERY.out.consensus,
            DRIVER_DISCOVERY.out.raw,
            ch_elements,
            channel.value([ [ id: 'GRCh38' ], file(refs.fasta, checkIfExists: true), file(refs.fasta_fai, checkIfExists: true) ]),
            ch_ofml_score,
            ofml_config,
            bgdata_genome,
            callers,
            params.null_replicates,
            params.seed,
            element_classes,
            // --null_exclude_drivers: the PCAWG Sanger exclusion (CDS of the GTF, TERT promoter, NEAT1, MALAT1)
            params.null_exclude_drivers ? file(refs.gencode_gtf, checkIfExists: true) : [],
            params.null_exclude_drivers ? file("${projectDir}/assets/null_exclude_regions.GRCh38.bed", checkIfExists: true) : []
        )
        ch_null_calibration = NULL_CALIBRATION.out.calibration
        ch_null_fpr         = NULL_CALIBRATION.out.fpr
    }
    //
    // Post-filter flags and the long-form evidence table (D33). Added files only: the consensus
    // is not filtered or re-ranked; tiers are assigned downstream.
    //
    def ch_evidence = channel.empty()
    def ch_evidence_inputs = channel.empty()
    if (params.run_driver_evidence) {
        // coordinate provenance of each cohort's mutations: GRCh37/hg19 rows are lifted
        def ch_cohort_coordinates = ch_samplesheet
            .map { meta, _mutations, _vcf, _index, _maf -> [ meta.cohort, (meta.assembly_declared ?: 'GRCh38') in [ 'GRCh37', 'hg19' ] ? 'lifted' : 'native' ] }
            .unique()
            .groupTuple()
            .map { cohort, labels -> [ cohort, labels.unique().size() > 1 ? 'mixed' : labels[0] ] }
        // a pool carries the provenance of its member cohorts
        def ch_coordinates = ch_cohort_coordinates.mix(
            ch_cohort_coordinates
                .combine(ch_pool_of, by: 0)
                .map { _cohort, label, pool -> [ pool, label ] }
                .groupTuple()
                .map { pool, labels -> [ pool, labels.unique().size() > 1 ? 'mixed' : labels[0] ] }
        )
        def ch_cons_by_id = DRIVER_DISCOVERY.out.consensus.map { meta, consensus -> [ meta.id, meta, consensus ] }
        def ch_flags_by_id = ch_element_flags.map { meta, flags -> [ meta.id, flags ] }
        // OncodriveCLUSTL native table (cluster counts per element), when the caller runs
        def ch_clustl_by_id = DRIVER_DISCOVERY.out.raw
            .filter { _meta, table -> table.name.endsWith('.oncodriveclustl.tsv') }
            .map { meta, table -> [ meta.id, table ] }
        POSTFILTERFLAGS(
            ch_cons_by_id
                .join(ch_flags_by_id, remainder: true)
                .filter { _id, meta, _consensus, _flags -> meta != null }
                .map { _id, meta, consensus, flags -> [ meta, consensus, flags ?: [] ] }
        )
        // WRITEDRIVEREVIDENCE runs after the annotation and context layers (below), whose summary
        // tables it reads when a layer is on
        ch_evidence_inputs = ch_cons_by_id
            .join(ch_flags_by_id, remainder: true)
            .filter { _id, meta, _consensus, _flags -> meta != null }
            .join(POSTFILTERFLAGS.out.postfilter.map { meta, postfilter -> [ meta.id, postfilter ] })
            .join(ch_null_calibration.map { meta, calibration -> [ meta.id, calibration ] }, remainder: true)
            .filter { _id, meta, _consensus, _flags, _postfilter, _calibration -> meta != null }
            .join(ch_clustl_by_id, remainder: true)
            .filter { _id, meta, _consensus, _flags, _postfilter, _calibration, _clustl -> meta != null }
            .join(ch_coordinates)
    }
    // remainder: true and the size check: a cohort with fewer caller tables than callers stops the
    // run instead of being dropped by groupTuple
    def n_harmonised = harmonised_callers.size()
    RUNSUMMARYMQC(
        DRIVER_DISCOVERY.out.consensus
            .join(
                DRIVER_DISCOVERY.out.raw
                    .groupTuple(size: n_harmonised, remainder: true)
                    .map { meta, tables ->
                        if (tables.size() != n_harmonised) {
                            error("CALLER_TABLE_MISSING: cohort ${meta.id} has ${tables.size()} caller table(s), expected ${n_harmonised} (${harmonised_callers.join(', ')}).")
                        }
                        [ meta, tables ]
                    }
            )
    )
    ch_multiqc_files = ch_multiqc_files.mix(RUNSUMMARYMQC.out.sections.map { _meta, sections -> sections })

    //
    // MODULE: cross-cohort summary (D69), for a run with two or more cohorts (pools included):
    // where each significant element is significant. Read from the consensus tables only.
    //
    if (samplesheetCohortTypes().size() + pools.size() > 1) {
        CROSSCOHORTSUMMARY(
            DRIVER_DISCOVERY.out.consensus
                .map { _meta, consensus -> consensus }
                .toSortedList { a, b -> a.name <=> b.name }
                .map { tables -> [ [ id: 'cross_cohort' ], tables ] },
            ch_pool_member_tables.toSortedList { a, b -> a.name <=> b.name }
        )
        ch_multiqc_files = ch_multiqc_files.mix(CROSSCOHORTSUMMARY.out.mqc.map { _meta, mqc -> mqc })
    }

    //
    // References for the annotation layers. The nearest-gene table uses a sorted gene TSS BED:
    // --gene_tss_bed, or one built from --gencode_gtf by assets/awk/gene_tss.awk (TSS = gene
    // start on +, gene end on -). Without either, no nearest-gene table is written.
    //
    def ch_gene_tss = channel.empty()
    if (params.gene_tss_bed) {
        ch_gene_tss = channel.value([ [ id: 'gene_tss' ], file(params.gene_tss_bed, checkIfExists: true) ])
    } else if (refs.gencode_gtf) {
        def gtf = file(refs.gencode_gtf, checkIfExists: true)
        GENE_TSS(
            channel.of([ [ id: gtf.name.replaceAll(/\.gtf(\.gz)?$/, '') ], gtf, 'tss.bed' ]),
            file("${projectDir}/assets/awk/gene_tss.awk", checkIfExists: true),
            false
        )
        ch_gene_tss = GENE_TSS.out.output
    } else {
        log.warn "Neither --gene_tss_bed nor --gencode_gtf is set: the nearest-gene table is not written"
    }

    // ENCODE peak files, one per tissue and layer: <regulatory_peaks_dir>/<tissue>/<layer>.<accession>.bed.gz
    def ch_peaks = channel.empty()
    if (params.run_regulatory_context) {
        ch_peaks = channel.fromPath("${refs.regulatory_peaks_dir}/*/*.{bed,bed.gz}", checkIfExists: true)
            .map { peak -> [ peakFileMeta(peak), peak ] }
    }

    def ch_vep_cache = channel.empty()
    if (params.run_vep) {
        ch_vep_cache = channel.value([ [ id: "vep_${params.vep_cache_version}" ], file(refs.vep_cache, checkIfExists: true) ])
    }
    def motifs = params.run_motifbreakr
        ? file(refs.jaspar_motifs, checkIfExists: true)
        : []
    // AlphaGenome AVI score file and its .tbi for the VEP AVI plugin (validated before any task)
    def avi_files = params.run_alphagenome_avi
        ? [ file(refs.alphagenome_avi, checkIfExists: true), file("${refs.alphagenome_avi}.tbi", checkIfExists: true) ]
        : []

    //
    // SUBWORKFLOW: annotation layers (none of them filters or re-ranks a candidate)
    //
    EXPLAIN(
        DRIVER_DISCOVERY.out.consensus,
        ch_mutations,
        ch_elements,
        ch_gene_tss,
        ch_peaks,
        ch_vep_cache,
        file("${projectDir}/assets/awk", checkIfExists: true),
        motifs,
        [ regctx: params.run_regulatory_context, vep: params.run_vep, motifs: params.run_motifbreakr,
          vep_cache_version: params.vep_cache_version, avi: params.run_alphagenome_avi, opencravat: params.run_opencravat ],
        avi_files
    )
    ch_multiqc_files = ch_multiqc_files.mix(EXPLAIN.out.mqc)

    //
    // SUBWORKFLOW: context layers (COSMIC, cancer gene list, ENCODE-rE2G, SCREEN V4). Each is off
    // by default; with all of them off this block creates no process. Annotation only.
    //
    def ch_context_tables = channel.empty()
    if (params.run_cosmic_context || params.cancer_gene_list || params.run_enhancer_gene_links || params.run_ccre_overlay) {
        def re2g     = params.run_enhancer_gene_links ? enhancerGeneFiles(refs) : [ tissues: [], files: [], n_files: '' ]
        def celltype = params.run_ccre_overlay && params.ccre_celltype_tissues ? ccreCelltypeFiles(refs) : [ files: [] ]
        CONTEXT_LAYERS(
            DRIVER_DISCOVERY.out.consensus,
            EXPLAIN.out.significant,
            EXPLAIN.out.candidates,
            EXPLAIN.out.nearest,
            EXPLAIN.out.midpoints,
            ch_gene_tss,
            params.run_cosmic_context ? channel.value(file(params.cosmic_ncv, checkIfExists: true)) : channel.empty(),
            channel.fromList(re2g.files),
            params.run_ccre_overlay ? channel.value([ [ id: 'ccre_v4' ], file(refs.ccre_v4_bed, checkIfExists: true) ]) : channel.empty(),
            channel.fromList(celltype.files),
            params.cancer_gene_list ? file(params.cancer_gene_list, checkIfExists: true) : [],
            file("${projectDir}/assets/awk", checkIfExists: true),
            [ cosmic: params.run_cosmic_context, cosmic_release: params.cosmic_release, cosmic_md5: params.cosmic_ncv_md5 ?: '',
              re2g: params.run_enhancer_gene_links, re2g_tissues: re2g.tissues.join(','), re2g_n_files: re2g.n_files,
              ccre: params.run_ccre_overlay, ccre_celltype: celltype.files.size() > 0, gene_list_name: params.cancer_gene_list_name ?: '' ]
        )
        ch_context_tables = CONTEXT_LAYERS.out.cosmic_elements
            .mix(CONTEXT_LAYERS.out.cancer_genes, CONTEXT_LAYERS.out.re2g_summary, CONTEXT_LAYERS.out.ccre_summary)
    }

    //
    // MODULE: indel-process check (D64), with --test_indels and a GENCODE GTF: the per-gene test of
    // PCAWG for localized indel hypermutation and per-element indel counts. Tables only.
    //
    def ch_indel_process = channel.empty()
    if (params.test_indels) {
        if (refs.gencode_gtf) {
            INDELPROCESS(
                ch_mutations
                    .map { meta, mutations -> [ meta.id, meta, mutations ] }
                    .join(DRIVER_DISCOVERY.out.consensus.map { meta, consensus -> [ meta.id, consensus ] })
                    .map { _id, meta, mutations, consensus -> [ meta, mutations, consensus ] },
                ch_elements,
                file(refs.gencode_gtf, checkIfExists: true)
            )
            ch_indel_process = INDELPROCESS.out.elements
        } else {
            log.warn "INDEL_PROCESS_GTF_MISSING: --test_indels is on but no GENCODE GTF is set (--gencode_gtf, or gtf in the datasheet): the indel-process tables are not written"
        }
    }

    //
    // MODULE: long-form evidence table (D33). With a layer on, one set of summary items per
    // significant element from that layer's table (S7A.33); with every layer off the tables list is
    // empty and the table is unchanged. Evidence never filters or re-ranks.
    //
    if (params.run_driver_evidence) {
        def ch_layer_tables = EXPLAIN.out.avi_summary
            .mix(EXPLAIN.out.opencravat, ch_context_tables, ch_null_fpr, ch_indel_process)
            .map { meta, table -> [ meta.id, table ] }
            .groupTuple()
            .map { id, tables -> [ id, tables.sort { table -> table.name } ] }
        WRITEDRIVEREVIDENCE(
            ch_evidence_inputs
                .join(ch_layer_tables, remainder: true)
                .filter { _id, meta, _consensus, _flags, _postfilter, _calibration, _clustl, _coordinates, _tables -> meta != null }
                .map { _id, meta, consensus, flags, postfilter, calibration, clustl, coordinates, tables ->
                    [ meta, consensus, flags ?: [], postfilter, calibration ?: [], coordinates, clustl ?: [], tables ?: [] ]
                },
            file("${projectDir}/assets/evidence_sources.tsv", checkIfExists: true),
            workflow.manifest.version
        )
        ch_evidence = WRITEDRIVEREVIDENCE.out.evidence
    }

    //
    // Optional cohort-level QC: mutational-signature activities per sample. The SBS96 matrix is
    // counted on the pipeline's GRCh38 FASTA (SBS96MATRIX) and SigProfilerExtractor runs on it, so
    // no SigProfiler reference is downloaded. No element filter and no scoring use these activities.
    //
    if (params.run_sigprofiler) {
        SBS96MATRIX(
            ch_mutations,
            channel.value([ [ id: 'GRCh38' ], file(refs.fasta, checkIfExists: true), file(refs.fasta_fai, checkIfExists: true) ])
        )
        SIGPROFILEREXTRACTOR(SBS96MATRIX.out.matrix, params.seed)
        // per-sample COSMIC SBS96 activities reach MultiQC as custom content (assets/multiqc_config.yml)
        ch_multiqc_files = ch_multiqc_files.mix(SIGPROFILEREXTRACTOR.out.activities.map { _meta, activities -> activities })
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'noncodingdrivers_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'noncodingdrivers'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:
    mutations      = ch_mutations                      // channel: [ val(meta), path(mutations) ] one table per cohort
    consensus      = DRIVER_DISCOVERY.out.consensus    // channel: [ val(meta), path(consensus) ]
    candidates     = EXPLAIN.out.candidates            // channel: [ val(meta), path(candidates) ]
    variant_flags  = ch_variant_flags                  // channel: [ val(meta), path(variant_flags.tsv) ]
    element_flags  = ch_element_flags                  // channel: [ val(meta), path(element_flags.tsv) ]
    null_calibration = ch_null_calibration             // channel: [ val(meta), path(null_calibration.tsv) ]
    evidence       = ch_evidence                       // channel: [ val(meta), path(driver_evidence.tsv) ]
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                       // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
