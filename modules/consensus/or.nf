process CONSENSUS_OR {
    tag "$donor"
    publishDir "${params.outdir}/consensus", mode: 'copy', overwrite: true
    input:
    val donor
    path 'conbase.tsv'
    path 'hc.tsv'
    path 'scan2.tsv'
    path(sheet, stageAs: 'cells.csv')
    path(helpers, stageAs: 'helpers/*')

    output:
    path "${donor}.*.tsv"

    script:
    """
    python3 -B "helpers/consensus_or.py" ${sheet ? '--samplesheet cells.csv' : ''} --conbase conbase.tsv --hc hc.tsv --scan2 scan2.tsv \\
        --out-consensus ${donor}.consensus_or.tsv --out-missed ${donor}.missed_by_caller.tsv \\
        --out-summary ${donor}.summary_metrics.tsv
    """
}
