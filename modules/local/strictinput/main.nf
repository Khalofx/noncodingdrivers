process STRICTINPUT {
    tag "${meta.id}"
    label 'process_medium'
    cache 'deep'
    container 'ghcr.io/khalofx/noncodingdrivers-utils@sha256:9c8a5f128d8c64e581c977d58950ac700b6aabf9903e40af77e2e25db6599c6f'

    input:
    tuple val(meta), val(config64), path(variants, stageAs: 'variants/????/*')
    path(bundle, stageAs: 'bundle')
    path(datasheet, stageAs: 'datasheet.yml')
    path(genome, stageAs: 'caller.tsv')

    output:
    tuple val(meta), path('strict'), emit: audit
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    if (!task.container.toString().replaceFirst(/^docker:\/\//, '').equals('ghcr.io/khalofx/noncodingdrivers-utils@sha256:9c8a5f128d8c64e581c977d58950ac700b6aabf9903e40af77e2e25db6599c6f')) {
        error('Unexpected resolved strict container')
    }
    def caller = genome ? '--caller caller.tsv' : ''
    """
    validate_canonical_snvs.py '${config64}' ${caller}
    """
}
