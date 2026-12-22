process STRICTREPORT {
    tag "${meta.id}"
    label 'process_single'
    cache 'deep'
    container 'ghcr.io/khalofx/noncodingdrivers-utils@sha256:9c8a5f128d8c64e581c977d58950ac700b6aabf9903e40af77e2e25db6599c6f'

    input:
    tuple val(meta), path(audit, stageAs: 'audit')
    path(caller_file, stageAs: 'native.tsv')

    output:
    tuple val(meta), path('exploratory'), emit: report
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    if (!task.container.toString().replaceFirst(/^docker:\/\//, '').equals('ghcr.io/khalofx/noncodingdrivers-utils@sha256:9c8a5f128d8c64e581c977d58950ac700b6aabf9903e40af77e2e25db6599c6f')) {
        error('Unexpected resolved strict container')
    }
    def option = caller_file ? '--native native.tsv' : ''
    """
    validate_qualification.py audit exploratory ${option}
    """
}
