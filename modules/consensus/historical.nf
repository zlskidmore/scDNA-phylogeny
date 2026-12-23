process HISTORICAL_MERGE {
    tag "$donor"
    publishDir "${params.outdir}/presence", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }
    input:
    val donor
    tuple path('conbase.tsv'), path('conbase_counts')
    tuple path('hc.tsv'), path('hc_counts')
    tuple path('scan2.tsv'), path('scan2_counts')
    path 'bulk.tsv'
    path(helpers, stageAs: 'helpers/*')

    output:
    path "${donor}.*.tsv"
    path 'presence', emit: matrices

    script:
    """
    for label in conbase hc scan2; do
        python3 -B "helpers/sam_counts_to_var_presence.py" -c 1 -a 1 "presence/\$label" "\$label.tsv" \${label}_counts/*.counts
    done
    python3 -B "helpers/rebuild_merged_varpresence.py" --bulk bulk.tsv ${params.historical_cell_names ? '' : '--exact-names'} \\
        --hc presence/hc/var_presence.tsv --conbase presence/conbase/var_presence.tsv \\
        --scan2 presence/scan2/var_presence.tsv --out ./${donor}.merged.tsv --summary ./${donor}.merged.summary.tsv
    """
}
