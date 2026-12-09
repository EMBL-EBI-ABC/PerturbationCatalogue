process MAVEDB_PORTAL_EXPORT {
    tag 'Export database-ready MAVE tables'
    label 'mavedb_processing'
    cache false

    input:
    tuple val(engine), val(outdir)

    output:
    path 'portal_export.done', emit: result

    script:
    """
    export PYTHONDONTWRITEBYTECODE=1
    ${MavedbCache.quote(engine.python)} ${MavedbCache.quote("${engine.scripts}/portal_export.py")} \\
        --outdir ${MavedbCache.quote(outdir)} --pipeline-lock-held
    touch portal_export.done
    """
}
