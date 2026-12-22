process HC_NORMAL_ANNOTATION {
    tag "$donor"
    publishDir "${params.outdir}/haplotypecaller/master_table", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }

    input:
    val donor
    path 'mt9.tsv'
    tuple val(sample), path('normal.bam'), path('normal.bam.bai')
    path 'normal.brc'
    tuple path('ref.fa'), path('ref.fa.fai')
    path(helpers, stageAs: 'helpers/*')

    output:
    path "${donor}.hc_mt9.clean_with_normal_stats.tsv", emit: annotated

    script:
    """
    python3 -B "helpers/hc_normal_annotation.py" mt9.tsv normal.bam normal.brc ref.fa > "${donor}.hc_mt9.clean_with_normal_stats.tsv"
    """
}
