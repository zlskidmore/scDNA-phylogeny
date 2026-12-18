process CONBASE_NORMALIZE {

    input:
    tuple val(donor_id), path(mutations)

    output:
    tuple val(donor_id), path("${donor_id}.conbase.normalized.tsv")

    script:
    """
    python3 "${projectDir}/bin/conbase_tsv_to_consensus_tsv.py" \\
        --in-tsv "${mutations}" \\
        --passing-only \\
        --out "${donor_id}.conbase.normalized.tsv"
    """
}
