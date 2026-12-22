process HC_MT9 {
    tag "$donor"
    publishDir "${params.outdir}/haplotypecaller/master_table", mode: 'copy', overwrite: true

    input:
    val donor
    path 'master.tsv'
    path 'blacklist.bed'
    val limits
    path(helpers, stageAs: 'helpers/*')

    output:
    path "${donor}.hc_mt9.clean.tsv", emit: table

    script:
    """
    PYTHONPATH=helpers python3 -B "helpers/hc_mt9.py" --master master.tsv --blacklist blacklist.bed \\
        --max-tumor-depth ${limits.tumor_depth} --max-normal-depth ${limits.normal_depth} \\
        --max-tumor-vaf ${limits.tumor_vaf} --max-normal-vaf ${limits.normal_vaf} \\
        --out "${donor}.hc_mt9.clean.tsv"
    """
}
