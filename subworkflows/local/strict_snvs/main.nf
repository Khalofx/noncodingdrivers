include { STRICTREPORT } from '../../../modules/local/strictreport'
include { STRICTINPUT     } from '../../../modules/local/strictinput'
include { GENOMEIDENTITY  } from '../../../modules/local/genomeidentity'
include { ACTIVEDRIVERWGS } from '../../../modules/local/activedriverwgs'

workflow STRICT_SNVS {
    take:
    samplesheet

    main:
    def bundle = file(params.strict_bundle, checkIfExists: true)
    def datasheet = file("${projectDir}/assets/references/GRCh38.yml", checkIfExists: true)
    def code_files = [
        'bin/validate_qualification.py', 'bin/simulate_null.py', 'modules/local/strictreport/main.nf',
        'assets/schema_qualification.json', 'assets/schema_strict_lock.json',
        'bin/validate_canonical_snvs.py', 'bin/resolve_donors.py', 'bin/callable_regions.py',
        'bin/filter_hypermutators.py', 'bin/run_activedriverwgs.R', 'modules/local/genomeidentity/main.nf',
        'modules/local/activedriverwgs/main.nf', 'modules/local/strictinput/main.nf',
        'subworkflows/local/strict_snvs/main.nf', 'nextflow_schema.json', 'nextflow.config', 'conf/modules.config',
        'main.nf', 'assets/schema_input.json', 'conf/test_strict.config',
        'subworkflows/local/utils_nfcore_noncodingdrivers_pipeline/main.nf'
    ]
    def code_hashes = code_files.collectEntries { name ->
        def bytes = file("${projectDir}/${name}").bytes
        [(name): java.security.MessageDigest.getInstance('SHA-256').digest(bytes).encodeHex().toString()]
    }
    def images = [:]
    ['strictreport': 'utils', 'strictinput': 'utils', 'genomeidentity': 'activedriverwgs', 'activedriverwgs': 'activedriverwgs'].each { module, image ->
        def source = file("${projectDir}/modules/local/${module}/main.nf").text
        def digest = (source =~ /@sha256:[a-f0-9]{64}/).findAll().unique()
        if (digest.size() != 1 || (images[image] && images[image] != digest[0].substring(1))) {
            error("Inconsistent strict image digest for ${image}")
        }
        images[image] = digest[0].substring(1)
    }
    ch_inputs = samplesheet.collect(flat: false).map { rows ->
        def cohort = rows[0][0].cohort
        def metas = rows.collect { r ->
            [cohort: r[0].cohort, assembly: r[0].assembly_declared, entry: r[0].entry, tumour: r[0].vcf_tumour_id]
        }
        def config = [
            cohort: cohort, sources: metas, rule: params.hypermutator_filter,
            minimum: params.hypermutator_min_mutations, factor: params.hypermutator_iqr_factor,
            seed: params.seed, nextflow: nextflow.version.toString(), revision: workflow.commitId ?: 'local_worktree',
            source_sha256: code_hashes, external_config: 'disabled',
            images: images,
            profile: workflow.profile, version: workflow.manifest.version,
            active_driver: params.run_activedriverwgs, shard_size: params.adwgs_shard_size,
        ]
        def encoded = groovy.json.JsonOutput.toJson(config).bytes.encodeBase64().toString()
        tuple([id: cohort, strict_audit: true], encoded, rows.collect { r -> r[1] ?: r[2] ?: r[4] })
    }

    if (params.run_activedriverwgs) {
        GENOMEIDENTITY(bundle)
        ch_genome = GENOMEIDENTITY.out.identity
    } else {
        ch_genome = channel.value([])
    }

    STRICTINPUT(ch_inputs, bundle, datasheet, ch_genome)
    if (params.run_activedriverwgs) {
        ch_ready = STRICTINPUT.out.audit.filter { _meta, folder ->
            folder.resolve('caller_ready').exists()
        }.multiMap { meta, folder ->
            calls: tuple(meta, folder.resolve('mutations.tsv'))
            regions: tuple(meta, folder.resolve('tested.bed'))
        }
        ACTIVEDRIVERWGS(ch_ready.calls, ch_ready.regions)
        ch_native = ACTIVEDRIVERWGS.out.results.map { _meta, result -> result }.ifEmpty { [] }
    } else {
        ch_native = channel.value([])
    }
    STRICTREPORT(STRICTINPUT.out.audit, ch_native)

    channel.topic('versions')
        .distinct()
        .map { process, tool, version ->
            [process.tokenize(':').last(), "  ${tool}: ${version}"]
        }
        .groupTuple(by: 0)
        .map { process, tools -> "${process}:\n${tools.unique().sort().join('\n')}" }
        .collectFile(storeDir: "${params.outdir}/pipeline_info", name: 'strict_versions.yml', sort: true, newLine: true)

    emit:
    audit = STRICTINPUT.out.audit
    report = STRICTREPORT.out.report
}
