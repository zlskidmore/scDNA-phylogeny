process SELECT_HC4K {
    tag "$donor"
    publishDir "${params.outdir}/haplotypecaller", mode: 'copy'

    input:
    val donor
    path annotated

    output:
    path "${donor}.hc4k.tsv", emit: sites

    script:
    """
    python3 "${projectDir}/bin/hc4k.py" "${annotated}" "${donor}.hc4k.tsv"
    """
}
