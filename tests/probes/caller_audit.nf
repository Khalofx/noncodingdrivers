// Review-only processes. No production workflow includes this file.
// Staging the adapter explicitly also makes the executable part of the task key.
process FINALIZE_AUDIT {
    tag 'synthetic'
    publishDir "${params.outdir}/review-probe", mode: 'copy', pattern: 'versions.yml', overwrite: false

    input:
    tuple val(plan_sha256), path(bundle, stageAs: 'input')
    path adapter, stageAs: 'review.py'

    output:
    path 'review', emit: ledger
    path 'versions.yml', emit: versions

    script:
    if (!(plan_sha256 ==~ /[0-9a-f]{64}/)) {
        error 'Expected a frozen plan digest'
    }
    """
    python3 review.py --bundle input --plan-sha256 ${plan_sha256} --out review
    python3 - <<'PY'
    import json, sys
    with open('versions.yml', 'x') as out:
        print('FINALIZE_AUDIT:', file=out)
        print('  python:', '.'.join(map(str, sys.version_info[:3])), file=out)
        with open('review/run.json') as run:
            print('  schema:', json.load(run)['schema'], file=out)
    PY
    """
}

// Staging and command validation only. Licensed execution is separately isolated.
process SIGNATURE_PREFLIGHT {
    tag "$arm"

    input:
    tuple val(arm), path(fixture, stageAs: 'fixture'), path(signature, stageAs: 'signature.json')
    path adapter, stageAs: 'preflight.py'

    output:
    path 'command.json', emit: command

    script:
    if (!(arm ==~ /[a-z]+_[a-z]+/)) {
        error 'Invalid audit arm'
    }
    def option = signature ? '--audit_signature signature.json' : ''
    """
    python3 preflight.py --fixture fixture --arm ${arm} ${option}
    """
}

workflow CALLER_AUDIT {
    take:
    inputs
    adapter

    main:
    FINALIZE_AUDIT(inputs, adapter)

    emit:
    ledger = FINALIZE_AUDIT.out.ledger
    versions = FINALIZE_AUDIT.out.versions
}
