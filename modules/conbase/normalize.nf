process CONBASE_NORMALIZE {

    publishDir "${params.outdir}/conbase", mode: 'copy', overwrite: true

    input:
    tuple val(donor_id), path(mutations)
    path(helpers, stageAs: 'helpers/*')

    output:
    tuple val(donor_id), path("${donor_id}.conbase.normalized.tsv")

    script:
    """
    python3 -B "helpers/conbase_tsv_to_consensus_tsv.py" \\
        --in-tsv "${mutations}" \\
        --passing-only \\
        --out "${donor_id}.conbase.normalized.tsv"
    """
}
