process HC_MASTER_TABLE {
    tag "$donor"
    publishDir "${params.outdir}/haplotypecaller/master_table", mode: 'copy', overwrite: true

    input:
    val donor
    path 'candidates.tsv'
    tuple path('tumor.counts'), path('normal.counts')
    path(helpers, stageAs: 'helpers/*')

    output:
    path "${donor}.hc_master_table.tsv", emit: table

    script:
    """
    python3 -B "helpers/hc_master_table.py" --candidates candidates.tsv \\
        --tumor tumor.counts --normal normal.counts --out "${donor}.hc_master_table.tsv"
    """
}
