process SELECT_HC4K {
    tag "$donor"
    publishDir "${params.outdir}/haplotypecaller", mode: 'copy', overwrite: true

    input:
    val donor
    path annotated
    path(helpers, stageAs: 'helpers/*')

    output:
    path "${donor}.hc4k.tsv", emit: sites

    script:
    """
    python3 -B "helpers/hc4k.py" "${annotated}" "${donor}.hc4k.tsv"
    """
}
