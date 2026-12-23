process BULK_CELL_PRESENCE {
    tag "$donor"
    container 'python:3.12.8-bookworm'
    publishDir "${params.outdir}/presence", mode: 'copy', overwrite: true,
        saveAs: { n -> task.ext.curated ? null : n }

    input:
    val donor
    tuple path('sites.tsv'), path('counts')
    path 'sam_counts_to_var_presence.py'

    output:
    path 'bulk/var_presence.tsv', emit: matrix

    script:
    """
    python3 -B sam_counts_to_var_presence.py -c 1 -a 1 bulk sites.tsv counts/*.counts
    """
}
